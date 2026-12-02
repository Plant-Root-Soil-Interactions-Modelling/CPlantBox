import math

import vtk


def _evaluate_whole_kernel_point(
    x: float,
    y: float,
    z: float,
    length: float,
    tip_length: float,
    width: float,
    thickness: float,
    point_sharpness: float,
    dent_depth: float,
) -> tuple[float, float, float]:
    """
    Map unit-sphere coordinates (x, y, z) to a whole maize kernel approximation.
    -X: pointed tip/attachment end (ends at -0.5 * length * tip_length)
    +X: crown end
    Y: lateral width
    Z: thickness along cob compression axis
    """
    half_len = 0.5 * length
    tip_span = max(0.05, min(1.0, tip_length)) * half_len

    # u = 0 at narrow tip (-X), u = 1 at broad crown (+X)
    u = 0.5 * (x + 1.0)

    if x < 0.0:
        new_x = x * tip_span
    else:
        crown_round = 1.0 - 0.10 * (max(0.0, (x - 0.75) / 0.25) ** 2)
        new_x = x * half_len * crown_round

    # Converges to 0 at u = 0 so the narrow end terminates at a point
    point_taper = u**point_sharpness

    asym_y = 1.0 + 0.04 * u * math.sin(2.0 * math.pi * u) * z
    asym_z = 1.0 - 0.03 * u * math.cos(math.pi * u) * y

    new_y = y * (0.5 * width) * point_taper * asym_y
    new_z = z * (0.5 * thickness) * point_taper * asym_z

    if dent_depth > 0.0 and x > 0.0:
        radial_dist_sq = (y / 0.65) ** 2 + (z / 0.65) ** 2
        crown_weight = max(0.0, (x - 0.35) / 0.65) ** 1.5
        dent_profile = math.exp(-2.2 * radial_dist_sq) * crown_weight
        new_x -= dent_depth * dent_profile

    return (new_x, new_y, new_z)


def _clip_and_cap_polydata(
    poly: vtk.vtkPolyData,
    origin: tuple[float, float, float],
    normal: tuple[float, float, float],
) -> vtk.vtkPolyData:
    """
    Clip a closed surface against a plane and cap the cut cross-section
    using vtkClipClosedSurface so broken half-kernels remain watertight solids.
    """
    plane = vtk.vtkPlane()
    plane.SetOrigin(*origin)
    plane.SetNormal(*normal)

    planes = vtk.vtkPlaneCollection()
    planes.AddItem(plane)

    clipper = vtk.vtkClipClosedSurface()
    clipper.SetInputData(poly)
    clipper.SetClippingPlanes(planes)
    clipper.SetScalarModeToNone()
    clipper.GenerateFacesOn()
    clipper.Update()

    normals = vtk.vtkPolyDataNormals()
    normals.SetInputConnection(clipper.GetOutputPort())
    normals.ComputePointNormalsOn()
    normals.ComputeCellNormalsOff()
    normals.SplittingOn()
    normals.SetFeatureAngle(45.0)
    normals.Update()

    return normals.GetOutput()


def build_prcfd_kernel_polydata(
    kernel_type: str = "whole",
    length: float = 1.2,
    tip_length: float = 0.72,
    width: float = 0.92,
    thickness: float = 0.48,
    theta_res: int = 64,
    phi_res: int = 64,
    point_sharpness: float = 0.85,
    dent_depth: float = 0.06,
    cut_position: float = 0.0,
    keep_crown_side: bool = True,
) -> vtk.vtkPolyData:
    """
    Build a whole or broken (half-kernel) maize particle following the
    whole-vs.-half-kernel geometric convention used in PRCFD fixed-bed drying studies.
    """
    sphere = vtk.vtkSphereSource()
    sphere.SetThetaResolution(theta_res)
    sphere.SetPhiResolution(phi_res)
    sphere.SetRadius(1.0)
    sphere.Update()

    base_poly = sphere.GetOutput()
    src_points = base_poly.GetPoints()
    num_pts = src_points.GetNumberOfPoints()

    deformed_points = vtk.vtkPoints()
    deformed_points.SetNumberOfPoints(num_pts)

    for i in range(num_pts):
        sx, sy, sz = src_points.GetPoint(i)
        nx, ny, nz = _evaluate_whole_kernel_point(
            sx,
            sy,
            sz,
            length=length,
            tip_length=tip_length,
            width=width,
            thickness=thickness,
            point_sharpness=point_sharpness,
            dent_depth=dent_depth,
        )
        deformed_points.SetPoint(i, nx, ny, nz)

    whole_poly = vtk.vtkPolyData()
    whole_poly.DeepCopy(base_poly)
    whole_poly.SetPoints(deformed_points)

    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(whole_poly)
    normals.ComputePointNormalsOn()
    normals.ComputeCellNormalsOff()
    normals.SplittingOn()
    normals.SetFeatureAngle(45.0)
    normals.Update()

    solid_poly = normals.GetOutput()

    if kernel_type.lower() == "broken":
        # Slice and cap across the kernel length to form a half-kernel
        bounds = solid_poly.GetBounds()
        x_min, x_max = bounds[0], bounds[1]
        clamped_frac = max(0.15, min(0.85, cut_position))
        cut_x = x_min + clamped_frac * (x_max - x_min)

        # Normal pointing toward +X keeps the crown half; -X keeps the tip half
        nx = 1.0 if keep_crown_side else -1.0
        solid_poly = _clip_and_cap_polydata(
            solid_poly,
            origin=(cut_x, 0.0, 0.0),
            normal=(nx, 0.0, 0.0),
        )

    return solid_poly


def create_slider(
    interactor: vtk.vtkRenderWindowInteractor,
    title: str,
    min_val: float,
    max_val: float,
    init_val: float,
    y_pos: float,
    callback,
) -> vtk.vtkSliderWidget:
    """Create a horizontal 2D slider widget in normalized display coordinates."""
    rep = vtk.vtkSliderRepresentation2D()
    rep.SetMinimumValue(min_val)
    rep.SetMaximumValue(max_val)
    rep.SetValue(init_val)
    rep.SetTitleText(title)

    rep.GetPoint1Coordinate().SetCoordinateSystemToNormalizedDisplay()
    rep.GetPoint1Coordinate().SetValue(0.28, y_pos)

    rep.GetPoint2Coordinate().SetCoordinateSystemToNormalizedDisplay()
    rep.GetPoint2Coordinate().SetValue(0.76, y_pos)

    rep.SetSliderLength(0.025)
    rep.SetSliderWidth(0.03)
    rep.SetTubeWidth(0.006)
    rep.SetEndCapWidth(0.015)

    rep.GetTitleProperty().SetFontSize(12)
    rep.GetTitleProperty().SetColor(0.95, 0.95, 0.95)
    rep.GetTitleProperty().BoldOff()
    rep.GetTitleProperty().ItalicOff()
    rep.GetTitleProperty().ShadowOn()

    rep.GetLabelProperty().SetFontSize(11)
    rep.GetLabelProperty().SetColor(0.85, 0.85, 0.85)
    rep.GetLabelProperty().BoldOff()
    rep.GetLabelProperty().ItalicOff()

    rep.GetSliderProperty().SetColor(0.95, 0.78, 0.16)
    rep.GetTubeProperty().SetColor(0.45, 0.48, 0.54)

    widget = vtk.vtkSliderWidget()
    widget.SetInteractor(interactor)
    widget.SetRepresentation(rep)
    widget.SetAnimationModeToAnimate()
    widget.EnabledOn()
    widget.AddObserver(vtk.vtkCommand.InteractionEvent, callback)
    return widget


def main() -> None:
    params = {
        "kernel_type": "whole",
        "length": 1.2,
        "tip_length": 0.72,
        "width": 0.92,
        "thickness": 0.48,
        "point_sharpness": 0.85,
        "dent_depth": 0.06,
        "cut_position": 0.50,
        "keep_crown_side": True,
    }

    kernel_data = build_prcfd_kernel_polydata(**params)

    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(kernel_data)

    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    prop = actor.GetProperty()
    prop.SetColor(0.95, 0.78, 0.16)
    prop.SetAmbient(0.15)
    prop.SetDiffuse(0.75)
    prop.SetSpecular(0.25)
    prop.SetSpecularPower(20.0)

    renderer = vtk.vtkRenderer()
    renderer.AddActor(actor)
    renderer.SetBackground(0.12, 0.14, 0.18)

    status_text = vtk.vtkTextActor()
    status_text.SetInput("Mode: WHOLE KERNEL  |  Keys: [b] Toggle Whole/Broken, [h] Flip Cut Half")
    status_text.GetTextProperty().SetFontSize(13)
    status_text.GetTextProperty().SetColor(0.95, 0.92, 0.80)
    status_text.GetTextProperty().BoldOff()
    status_text.SetPosition(18, 22)
    renderer.AddActor(status_text)

    key_light = vtk.vtkLight()
    key_light.SetPosition(3.0, 2.5, 4.0)
    key_light.SetFocalPoint(0.0, 0.0, 0.0)
    key_light.SetColor(1.0, 0.98, 0.92)
    key_light.SetIntensity(1.0)
    renderer.AddLight(key_light)

    render_window = vtk.vtkRenderWindow()
    render_window.AddRenderer(renderer)
    render_window.SetSize(920, 740)
    render_window.SetWindowName("PRCFD Maize Kernel Model: Whole vs. Broken (VTK)")

    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(render_window)
    interactor.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())

    def refresh_kernel() -> None:
        updated = build_prcfd_kernel_polydata(**params)
        mapper.SetInputData(updated)
        half_label = "Crown Half" if params["keep_crown_side"] else "Tip Half"
        mode_label = f"BROKEN ({half_label} @ {params['cut_position']:.2f})" if params["kernel_type"] == "broken" else "WHOLE KERNEL"
        status_text.SetInput(f"Mode: {mode_label}  |  Keys: [b] Toggle Whole/Broken, [h] Flip Cut Half")
        render_window.Render()

    def on_key_press(obj, event) -> None:
        key = obj.GetKeySym().lower()
        if key == "b":
            params["kernel_type"] = "broken" if params["kernel_type"] == "whole" else "whole"
            refresh_kernel()
        elif key == "h":
            params["keep_crown_side"] = not params["keep_crown_side"]
            refresh_kernel()

    def on_tip_length(obj, event) -> None:
        params["tip_length"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    def on_sharpness(obj, event) -> None:
        params["point_sharpness"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    def on_cut_position(obj, event) -> None:
        params["cut_position"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    interactor.AddObserver("KeyPressEvent", on_key_press)

    sliders = [
        create_slider(
            interactor,
            "Tip Length",
            0.10,
            1.00,
            params["tip_length"],
            0.18,
            on_tip_length,
        ),
        create_slider(
            interactor,
            "Point Sharpness",
            0.30,
            2.00,
            params["point_sharpness"],
            0.12,
            on_sharpness,
        ),
        create_slider(
            interactor,
            "Cut Position (Broken)",
            0.15,
            0.85,
            params["cut_position"],
            0.06,
            on_cut_position,
        ),
    ]

    axes = vtk.vtkAxesActor()
    axes.SetTotalLength(0.4, 0.4, 0.4)
    axes.AxisLabelsOff()
    orientation_widget = vtk.vtkOrientationMarkerWidget()
    orientation_widget.SetOrientationMarker(axes)
    orientation_widget.SetInteractor(interactor)
    orientation_widget.SetViewport(0.0, 0.8, 0.18, 1.0)
    orientation_widget.EnabledOn()
    orientation_widget.InteractiveOff()

    renderer.ResetCamera()
    renderer.GetActiveCamera().Azimuth(35)
    renderer.GetActiveCamera().Elevation(25)
    renderer.ResetCameraClippingRange()

    render_window.Render()
    interactor.Initialize()
    interactor.Start()
    del sliders


if __name__ == "__main__":
    main()
