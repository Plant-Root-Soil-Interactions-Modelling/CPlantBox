"""
vtk_animate.py  –  VTK-based animation of CPlantBox root systems

Provides :class:`AnimateRoots`, which renders a growing root system (and
optionally a soil grid / container) frame-by-frame in an interactive VTK
window or writes the frames to JPEG files for offline video assembly.

Typical usage::

    rs = pb.RootSystem()
    rs.openFile("params.xml")

    anim = AnimateRoots(rs)
    anim.root_name = "age" # type of scalar field used to colour the root segments
    anim.avi_name = "output_video.avi" # optional, if set jpgs are creaeted in subfolder

    anim.start()           # open VTK window and configure camera

    for t in simulation_times:
        rs.simulate(dt)
        anim.update()      # refresh the scene after each time step

    anim.run()             # enter the VTK event loop (blocking)

    make_video()  # creaets an mp4 fromm hte jpgs (if anim.avi_name was set)

Author: Daniel Leitner
"""

import os

import vtk

import plantbox as pb
from plantbox.visualisation.vtk_plot import (
    plot_container,
    plot_mesh,
    plot_plant,
    plot_roots,
    render_window,
    segs_to_polydata,
    uniform_grid,
    write_jpg,
)


class AnimateRoots:
    """Interactive VTK animation of a growing root system.

    The class manages a VTK render window that can be refreshed on demand
    (e.g. driven by a simulation timer) to show the current state of a
    :class:`plantbox.RootSystem` or :class:`plantbox.Plant`.  Optionally a
    soil wireframe grid and / or a container surface can be overlaid.

    Attributes
    ----------
    rootsystem : pb.Organism or pb.MappedSegments, optional
        The plant / root system to visualise.  If *None* no root actors are
        added.
    root_name : str
        Name of the scalar field used to colour the root segments.
        Defaults to ``"subType"``.
    plant : bool
        If *True* use :func:`plot_plant` (renders leaf surfaces as polygons
        in addition to the tube plot); if *False* use :func:`plot_roots`
        (tube plot only).  Default *False*.
    container_sdf : plantbox SDF, optional
        Signed-distance function of the container shape.  When set the
        container surface is computed once in :meth:`start` and reused each
        frame.
    soil : vtkUniformGrid or dumux-rosi solver, optional
        Soil data source used by :meth:`create_soil_actors`.  Must be set
        when :attr:`soil_data` is *True*.
    soil_data : bool
        Whether to visualise the soil grid.  Defaults to *False*.
    cuts : bool
        If *True* render the soil as pressure-head YZ cut planes (requires
        ``plot_mesh_yz`` to be implemented); if *False* render as a wireframe
        bounding box.  Default *False*.
    min, max, res : array-like
        Bounding-box minimum / maximum and cell resolution for the soil grid.
        Only used when :attr:`soil_data` is *True*.
    camera_settings : dict, optional
        Fixed camera (keys ``position``, ``focal_point``, ``view_up``,
        ``view_angle``, ``parallel_scale``, all optional), applied at every
        :meth:`update` instead of the automatic zoom-to-fit.  Press ``?`` in the
        window to print the current camera as such a dict.
    fix_camera : bool
        If *True* (and :attr:`camera_settings` is not set) the camera is fitted
        at the first :meth:`update` only and then kept, so the view does not
        change while the plant grows.  Default *False*.
    avi_name : str, optional
        Base name for JPEG frame export.  When set, each call to
        :meth:`update` creates a subdirectory named *avi_name* (if it does
        not already exist) and writes frames as
        ``<avi_name>/<avi_name><frame_index>.jpg``.
    """

    def __init__(self, rootsystem=None, container_sdf=None, add_params={}):
        # Root system data source
        self.rootsystem = rootsystem
        self.param_name = "subType"
        self.plant = False  # True → include leaf polygons via plot_plant
        self.add_params = add_params

        # Container (computed once in start, then reused)
        self.container_sdf = container_sdf
        self._container_actor = None

        # Soil overlay
        self.soil = None
        self.soil_data = False  # set to True together with self.soil to enable
        self.cuts = False  # True → YZ cut planes; False → wireframe box
        self.min = None
        self.max = None
        self.res = None

        # VTK state (populated by start())
        self.actors = []  # current list of vtkActors in the scene
        self.iren = None  # vtkRenderWindowInteractor
        self.color_bar = None  # active vtkScalarBarActor
        self.auto_bounds = True  # whether to auto-compute bounds from root segments
        self.bounds = None  # [xmin, xmax, ymin, ymax, zmin, zmax]

        # Current simulation time [days]; set this before each update() call
        # so that derived parameters such as "age" are computed correctly.
        self.simtime = 0.0

        # Optional fixed camera. By default the camera is reset (zoom to fit) at every update().
        # camera_settings: dict with optional keys position, focal_point, view_up, view_angle, parallel_scale;
        #                  it is applied at every update(), no automatic reset (press '?' in the window to print one).
        # fix_camera:      if True (and no camera_settings), the camera is fitted at the first update() only,
        #                  afterwards the camera is kept (including mouse interaction in the window).
        self.camera_settings = None
        self.fix_camera = False
        self._camera_fitted = False

        # Optional JPEG frame export
        self.avi_name = None
        self._frame_count = 0

        # Optional captions shown at bottom center, list of (start time, title, description)
        self.captions = []
        self.caption_title_size = 24
        self.caption_text_size = 18

        # Optional simulation time label at the top left
        self.show_time = False
        self.time_label = "Day"
        self.time_size = 20

    def set_captions(self, times, titles, descriptions=None):
        """Show a caption (title and description) at the bottom center of the window.

        Each caption is shown from its start time until the start time of the next one
        (the last caption stays until the end). Nothing is shown before the first start time.
        The caption is selected by :attr:`simtime`, which must be set before each :meth:`update`.

        @param times          caption start times [days], ascending
        @param titles         one title per start time
        @param descriptions   optional, one description per start time
        """
        if descriptions is None:
            descriptions = [""] * len(times)
        if not (len(times) == len(titles) == len(descriptions)):
            raise ValueError("times, titles and descriptions must have the same length.")
        self.captions = sorted(zip(times, titles, descriptions), key=lambda c: c[0])

    def _caption_actors(self):
        """Create the 2D text actors of the caption active at :attr:`simtime`, and the time label if :attr:`show_time`."""
        actors = []
        if self.show_time:
            actor = vtk.vtkTextActor()
            actor.SetInput(f"{self.time_label} {self.simtime:g}")
            prop = actor.GetTextProperty()
            prop.SetFontSize(self.time_size)
            prop.SetColor(0.0, 0.0, 0.0)
            prop.SetJustificationToLeft()
            prop.SetVerticalJustificationToTop()
            actor.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
            actor.SetPosition(0.02, 0.97)
            actors.append(actor)
        active = None
        for c in self.captions:
            if self.simtime >= c[0]:
                active = c
        if active is None:
            return actors
        for text, size, y, bold in ((active[2], self.caption_text_size, 0.03, False), (active[1], self.caption_title_size, 0.03 + 1.6 * self.caption_text_size / 800.0, True)):
            if not text:
                continue
            actor = vtk.vtkTextActor()
            actor.SetInput(text)
            prop = actor.GetTextProperty()
            prop.SetFontSize(size)
            prop.SetBold(bold)
            prop.SetColor(0.0, 0.0, 0.0)
            prop.SetJustificationToCentered()
            prop.SetVerticalJustificationToBottom()
            actor.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
            actor.SetPosition(0.5, y)
            actors.append(actor)
        return actors

    # ------------------------------------------------------------------
    # Public interface
    # ------------------------------------------------------------------

    def start(self, axis="x"):
        """Open the VTK render window and position the camera.

        Builds the initial scene (root actors, soil actors, and the container
        if :attr:`container_sdf` is set) and creates the interactor.
        Call :meth:`run` afterwards to enter the interactive event loop, or
        call :meth:`update` repeatedly from a simulation loop first.

        Parameters
        ----------
        axis : str
            Initial camera orientation.  One of:

            * ``"x"`` – look along the X-axis (Y-Z plane visible)
            * ``"y"`` – look along the Y-axis (X-Z plane visible)
            * ``"z"`` – look along the Z-axis (X-Y plane visible)
            * ``"v"`` – oblique view (30° azimuth / 30° elevation)
        """
        if self.container_sdf:
            container_actors, _, _ = plot_container(self.container_sdf, render=False)
            self._container_actor = container_actors[0]

        self.create_root_actors()
        self.create_soil_actors()
        if self._container_actor:
            self.actors.append(self._container_actor)

        self.iren = render_window(self.actors, "AnimateRoots", self.color_bar, self.bounds)
        self._set_camera(axis)

    def run(self):
        """Enter the VTK event loop (blocking).

        Starts the :class:`vtkRenderWindowInteractor`.  The window remains
        open until the user presses *e* (exit).

        Raises
        ------
        RuntimeError
            If :meth:`start` has not been called yet.
        """
        if self.iren is None:
            raise RuntimeError("Call start() before run().")
        self.iren.Start()

    def update(self):
        """Refresh the scene with the current simulation state.

        Removes all existing root and soil actors, rebuilds them from the
        current :attr:`rootsystem` / :attr:`soil` data, and triggers a VTK
        re-render.  The container actor is preserved across frames (it does
        not change during a simulation).

        If :attr:`avi_name` is set the rendered frame is also written to
        ``<avi_name>/<avi_name><frame_index>.jpg``.

        Raises
        ------
        RuntimeError
            If :meth:`start` has not been called yet.
        """
        if self.iren is None:
            raise RuntimeError("Call start() before update().")

        renWin = self.iren.GetRenderWindow()
        ren = renWin.GetRenderers().GetFirstRenderer()

        # Remove root / soil actors from the previous frame
        for a in self.actors:
            ren.RemoveActor(a)
        # Remove 2-D overlays (scalar bar) so they can be re-added below
        # GetActors2D is deprecated since VTK 9.7; GetViewProps also holds the 3-D
        # actors, so keep only the vtkActor2D ones (what GetActors2D used to return)
        for a in [p for p in ren.GetViewProps() if isinstance(p, vtk.vtkActor2D)]:
            ren.RemoveViewProp(a)
        if self.color_bar:
            ren.AddViewProp(self.color_bar)
        for a in self._caption_actors():
            ren.AddViewProp(a)

        self.actors = []
        self.create_root_actors()
        self.create_soil_actors()
        if self._container_actor:
            self.actors.append(self._container_actor)
        for a in self.actors:
            ren.AddActor(a)

        if self.camera_settings:
            self._apply_camera_settings(ren.GetActiveCamera())
            ren.ResetCameraClippingRange()
        elif self.fix_camera and self._camera_fitted:
            ren.ResetCameraClippingRange()
        else:
            ren.ResetCamera()
            self._camera_fitted = True
        self.iren.Render()

        if self.avi_name:
            self._save_frame(renWin)

    # ------------------------------------------------------------------
    # Actor builders
    # ------------------------------------------------------------------

    def create_root_actors(self):
        """Build VTK actors for the current root system state.

        Appends one or more actors to :attr:`actors` and updates
        :attr:`color_bar` and :attr:`bounds`.  Does nothing when
        :attr:`rootsystem` is *None*.
        """
        if self.rootsystem is None:
            return

        # Build an analyser so we can call addAge before creating polydata.
        # addAge is required for the "age" parameter (age = simtime - creationTime).
        ana = pb.SegmentAnalyser(self.rootsystem, self.add_params)

        ana.addAge(self.simtime)
        if self.plant:
            new_actors, root_cbar = plot_plant(ana, self.param_name, render=False)
        else:
            new_actors, root_cbar = plot_roots(ana, self.param_name, render=False)

        if isinstance(new_actors, list):
            self.actors.extend(new_actors)
        else:
            self.actors.append(new_actors)

        self.color_bar = root_cbar
        if self.auto_bounds:
            mn = ana.getMinBounds()
            mx = ana.getMaxBounds()
            self.bounds = [mn.x, mx.x, mn.y, mx.y, mn.z, mx.z]

    def create_soil_actors(self):
        """Build VTK actors for the soil grid overlay.

        Only executed when :attr:`soil_data` is *True* **and** :attr:`soil`
        is not *None*.  Appends actors to :attr:`actors` and updates
        :attr:`bounds`.

        Two display modes are available, controlled by :attr:`cuts`:

        * *False* (default) – render the grid as a wireframe bounding box
          using :func:`plot_mesh`.
        * *True* – render YZ cut planes of the pressure head.  This requires
          ``plot_mesh_yz`` (not yet implemented in vtk_plot.py).

        Raises
        ------
        NotImplementedError
            When :attr:`cuts` is *True* (``plot_mesh_yz`` is not yet available).
        """
        if not self.soil_data or self.soil is None:
            return

        if self.cuts:
            # TODO: implement plot_mesh_yz in vtk_plot.py and import it here.
            raise NotImplementedError("Cut-plane soil visualisation requires plot_mesh_yz, " "which is not yet available in vtk_plot.")

        grid = uniform_grid(self.min, self.max, self.res)
        mesh_actors, _ = plot_mesh(grid, "", "", render=False)
        if isinstance(mesh_actors, list):
            self.actors.extend(mesh_actors)
        else:
            self.actors.append(mesh_actors)
        self.bounds = grid.GetBounds()

    # ------------------------------------------------------------------
    # Private helpers
    # ------------------------------------------------------------------

    def _set_camera(self, axis):
        """Position the active camera according to *axis*.

        Parameters
        ----------
        axis : str
            One of ``"x"``, ``"y"``, ``"z"``, ``"v"`` (see :meth:`start`).
        """
        if self.bounds is None or self.iren is None:
            return
        renWin = self.iren.GetRenderWindow()
        ren = renWin.GetRenderers().GetItemAsObject(0)
        camera = ren.GetActiveCamera()
        z_mid = 0.5 * (self.bounds[4] + self.bounds[5])
        if axis == "x":
            camera.SetPosition([100, 0, z_mid])
            camera.SetViewUp(0, 0, 1)
        elif axis == "y":
            camera.SetPosition([0, 100, z_mid])
            camera.SetViewUp(0, 0, 1)
        elif axis == "z":
            camera.SetPosition([0, 0, 100])
            camera.SetViewUp(0, 1, 0)
        elif axis == "v":
            camera.SetPosition([100, 0, z_mid])
            camera.SetViewUp(0, 0, 1)
            camera.Azimuth(30)
            camera.Elevation(30)

    def _apply_camera_settings(self, camera):
        """Apply :attr:`camera_settings` (keys: position, focal_point, view_up, view_angle, parallel_scale) to *camera*."""
        s = self.camera_settings
        if s.get("position") is not None:
            camera.SetPosition(*s["position"])
        if s.get("focal_point") is not None:
            camera.SetFocalPoint(*s["focal_point"])
        if s.get("view_up") is not None:
            camera.SetViewUp(*s["view_up"])
        if s.get("view_angle") is not None:
            camera.SetViewAngle(s["view_angle"])
        if s.get("parallel_scale") is not None:
            camera.ParallelProjectionOn()
            camera.SetParallelScale(s["parallel_scale"])
        elif "parallel_scale" in s:
            camera.ParallelProjectionOff()
        camera.OrthogonalizeViewUp()

    def _save_frame(self, renWin):
        """Write the current render window to a JPEG file.

        Frames are saved as ``<avi_name>/<avi_name><frame_count>.jpg``.
        The subdirectory is created automatically if it does not exist.
        The internal frame counter is incremented after each save.

        Parameters
        ----------
        renWin : vtkRenderWindow
            The render window to capture.
        """
        os.makedirs(self.avi_name, exist_ok=True)
        filename = os.path.join(self.avi_name, f"{self.avi_name}{self._frame_count}")
        write_jpg(renWin, filename, magnification=1)
        print(f"saved {filename}.jpg")
        self._frame_count += 1

    def make_video(self, output_file=None, fps=10, codec="libx264"):
        """Assemble JPEG frames saved by :meth:`update` into a video via ffmpeg.

        Requires :attr:`avi_name` to be set and ffmpeg on ``PATH``.
        Input pattern: ``<avi_name>/<avi_name>%d.jpg``.

        @param output_file  output path incl. extension; defaults to ``<avi_name>.mp4``
        @param fps          frames per second (default 10)
        @param codec        ffmpeg codec (default ``"libx264"``; use ``"mpeg4"`` for .avi)
        """
        import subprocess

        if not self.avi_name:
            raise ValueError("avi_name is not set; no frames to assemble.")

        if output_file is None:
            output_file = f"{self.avi_name}.mp4"

        frame_pattern = os.path.join(self.avi_name, f"{self.avi_name}%d.jpg")

        cmd = ["ffmpeg", "-y", "-r", str(fps), "-i", frame_pattern, "-vcodec", codec, "-pix_fmt", "yuv420p", output_file]  # overwrite output without asking  # broad player compatibility

        print(f"Running: {' '.join(cmd)}")
        subprocess.run(cmd, check=True)
        print(f"Video saved to {output_file}")


class AnimatePlant(AnimateRoots):
    """just rename the class to AnimatePlant for clarity
    (and keep the old name for backward compatibility)"""

    def __init__(self, plant, add_params={}):
        super().__init__(plant, add_params=add_params)
