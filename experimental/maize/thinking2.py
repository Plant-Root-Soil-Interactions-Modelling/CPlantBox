import numpy as np
import vtk


def create_ellipsoid(center, radii, color):
    """Create an ellipsoid using vtkParametricFunctionSource."""
    sphere = vtk.vtkSphereSource()
    sphere.SetThetaResolution(12)
    sphere.SetPhiResolution(12)

    transform = vtk.vtkTransform()
    transform.Translate(*center)
    transform.Scale(*radii)

    transform_filter = vtk.vtkTransformPolyDataFilter()
    transform_filter.SetInputConnection(sphere.GetOutputPort())
    transform_filter.SetTransform(transform)
    transform_filter.Update()

    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputConnection(transform_filter.GetOutputPort())

    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.GetProperty().SetColor(*color)
    actor.GetProperty().SetSpecular(0.25)
    actor.GetProperty().SetSpecularPower(20)

    return actor


def create_maize_ear(
    length=0.18,
    radius=0.025,
    n_rows=14,
    n_kernels=28,
):
    """
    Create a coarse 3D maize ear.

    Parameters
    ----------
    length : float
        Ear length [m].
    radius : float
        Maximum cob radius [m].
    n_rows : int
        Number of longitudinal kernel rows.
    n_kernels : int
        Number of kernels per row.
    """

    actors = []

    # --------------------------------------------------
    # 1. Central cob
    # --------------------------------------------------

    cob = vtk.vtkCylinderSource()
    cob.SetRadius(radius * 0.78)
    cob.SetHeight(length)
    cob.SetResolution(48)
    cob.SetCenter(0, 0, length / 2)

    cob_mapper = vtk.vtkPolyDataMapper()
    cob_mapper.SetInputConnection(cob.GetOutputPort())

    cob_actor = vtk.vtkActor()
    cob_actor.SetMapper(cob_mapper)
    cob_actor.GetProperty().SetColor(0.85, 0.72, 0.42)

    actors.append(cob_actor)

    # --------------------------------------------------
    # 2. Individual kernels
    # --------------------------------------------------

    kernel_radius = radius * 0.22
    kernel_height = length / n_kernels * 0.82

    for row in range(n_rows):

        theta = 2.0 * np.pi * row / n_rows

        for i in range(n_kernels):

            z = length * (i + 0.5) / n_kernels

            # Taper towards the two ends
            taper = 0.65 + 0.35 * np.sin(np.pi * z / length)

            r = radius * taper

            x = r * np.cos(theta)
            y = r * np.sin(theta)

            # Slight variation in kernel size
            variation = 1.0 + 0.08 * np.sin(i * 2.3 + row)

            rx = kernel_radius * variation
            ry = kernel_radius * variation

            color = (0.95, 0.72 + 0.12 * np.sin(row * 0.7), 0.12)

            kernel = create_ellipsoid((x, y, z), (rx, ry, kernel_height / 2), color)

            actors.append(kernel)

    # --------------------------------------------------
    # 3. Tip
    # --------------------------------------------------

    tip = create_ellipsoid((0, 0, length), (radius * 0.45, radius * 0.45, radius * 0.6), (0.85, 0.72, 0.42))

    actors.append(tip)

    return actors


def visualize_maize_ear():

    actors = create_maize_ear(length=0.18, radius=0.025, n_rows=14, n_kernels=28)

    # Renderer
    renderer = vtk.vtkRenderer()
    renderer.SetBackground(0.12, 0.14, 0.18)

    for actor in actors:
        renderer.AddActor(actor)

    # Render window
    window = vtk.vtkRenderWindow()
    window.AddRenderer(renderer)
    window.SetSize(1000, 800)
    window.SetWindowName("3D Maize Ear")

    # Interactor
    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(window)

    # Camera
    renderer.ResetCamera()
    camera = renderer.GetActiveCamera()
    camera.Azimuth(25)
    camera.Elevation(20)
    renderer.ResetCameraClippingRange()

    window.Render()
    interactor.Start()


if __name__ == "__main__":
    visualize_maize_ear()
