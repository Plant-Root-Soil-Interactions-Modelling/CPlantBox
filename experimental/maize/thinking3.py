import math

import vtk


def build_pointed_maize_kernel_polydata(
    length: float = 1.2,
    tip_length: float = 0.72,
    width: float = 0.92,
    thickness: float = 0.48,
    theta_res: int = 64,
    phi_res: int = 64,
    point_sharpness: float = 0.85,
    dent_depth: float = 0.06,
) -> vtk.vtkPolyData:
    """
    Create a 3D maize kernel approximation whose narrow end tapers to a point
    and stops at `tip_length` (as a fraction of half-length along -X).
    """
    sphere = vtk.vtkSphereSource()
    sphere.SetThetaResolution(theta_res)
    sphere.SetPhiResolution(phi_res)
    sphere.SetRadius(1.0)
    sphere.Update()

    poly = sphere.GetOutput()
    points = poly.GetPoints()
    num_pts = points.GetNumberOfPoints()

    deformed_points = vtk.vtkPoints()
    deformed_points.SetNumberOfPoints(num_pts)

    half_len = 0.5 * length
    tip_span = max(0.05, min(1.0, tip_length)) * half_len

    for i in range(num_pts):
        x, y, z = points.GetPoint(i)

        # u = 0 at the pointed tip (-X), u = 1 at the crown (+X)
        u = 0.5 * (x + 1.0)

        if x < 0.0:
            new_x = x * tip_span
        else:
            crown_round = 1.0 - 0.10 * (max(0.0, (x - 0.75) / 0.25) ** 2)
            new_x = x * half_len * crown_round

        # Converges to 0 at u = 0 to form a single point at the tip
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

        deformed_points.SetPoint(i, new_x, new_y, new_z)

    kernel_poly = vtk.vtkPolyData()
    kernel_poly.DeepCopy(poly)
    kernel_poly.SetPoints(deformed_points)

    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(kernel_poly)
    normals.ComputePointNormalsOn()
    normals.ComputeCellNormalsOff()
    normals.SplittingOn()
    normals.SetFeatureAngle(45.0)
    normals.Update()

    return normals.GetOutput()


def create_slider(
    interactor: vtk.vtkRenderWindowInteractor,
    title: str,
    min_val: float,
    max_val: float,
    init_val: float,
    y_pos: float,
    callback,
) -> vtk.vtkSliderWidget:
    """Create a horizontal 2D slider widget along the bottom of the viewport."""
    rep = vtk.vtkSliderRepresentation2D()
    rep.SetMinimumValue(min_val)
    rep.SetMaximumValue(max_val)
    rep.SetValue(init_val)
    rep.SetTitleText(title)

    rep.GetPoint1Coordinate().SetCoordinateSystemToNormalizedDisplay()
    rep.GetPoint1Coordinate().SetValue(0.26, y_pos)

    rep.GetPoint2Coordinate().SetCoordinateSystemToNormalizedDisplay()
    rep.GetPoint2Coordinate().SetValue(0.74, y_pos)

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
        "length": 1.2,
        "tip_length": 0.72,
        "width": 0.92,
        "thickness": 0.48,
        "point_sharpness": 0.85,
        "dent_depth": 0.06,
    }

    kernel_data = build_pointed_maize_kernel_polydata(**params)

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

    key_light = vtk.vtkLight()
    key_light.SetPosition(3.0, 2.5, 4.0)
    key_light.SetFocalPoint(0.0, 0.0, 0.0)
    key_light.SetColor(1.0, 0.98, 0.92)
    key_light.SetIntensity(1.0)
    renderer.AddLight(key_light)

    render_window = vtk.vtkRenderWindow()
    render_window.AddRenderer(renderer)
    render_window.SetSize(900, 700)
    render_window.SetWindowName("Interactive Maize Kernel Parameters (VTK)")

    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(render_window)
    interactor.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())

    def refresh_kernel() -> None:
        updated = build_pointed_maize_kernel_polydata(**params)
        mapper.SetInputData(updated)
        render_window.Render()

    def on_tip_length(obj, event) -> None:
        params["tip_length"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    def on_sharpness(obj, event) -> None:
        params["point_sharpness"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    def on_dent_depth(obj, event) -> None:
        params["dent_depth"] = obj.GetRepresentation().GetValue()
        refresh_kernel()

    # Keep references alive so VTK widgets are not garbage-collected
    sliders = [
        create_slider(interactor, "Tip Length", 0.10, 1.00, params["tip_length"], 0.16, on_tip_length),
        create_slider(interactor, "Point Sharpness", 0.30, 2.00, params["point_sharpness"], 0.10, on_sharpness),
        create_slider(interactor, "Dent Depth", 0.00, 0.15, params["dent_depth"], 0.04, on_dent_depth),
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
