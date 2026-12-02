import numpy as np
import vtk


def signed_power(x, p):
    return np.sign(x) * np.abs(x) ** p


def create_maize_kernel(
    length=11.5,
    width=8.0,
    thickness=4.8,
    n_axial=80,
    n_angular=64,
    exponent=0.72,
):
    """
    Parametric maize kernel geometry.

    Dimensions in mm.

    The geometry is inspired by the particle geometry
    construction described in Liu et al. (2023).
    """

    points = vtk.vtkPoints()
    faces = vtk.vtkCellArray()

    # ------------------------------------------------
    # 1. Generate longitudinal cross-sections
    # ------------------------------------------------

    for i in range(n_axial + 1):

        u = i / n_axial

        # Longitudinal coordinate
        z = length * (u - 0.5)

        # Width profile:
        # narrow basal region, broad upper region
        basal_growth = 0.38 + 0.62 * (1.0 - np.exp(-8.0 * u))

        crown_taper = 1.0 - 0.16 * u**3

        shape = basal_growth * crown_taper

        a = width / 2.0 * shape
        b = thickness / 2.0 * shape

        # Slightly asymmetric cross-section
        center_x = 0.12 * width * (u - 0.5)

        for j in range(n_angular):

            theta = 2.0 * np.pi * j / n_angular

            c = np.cos(theta)
            s = np.sin(theta)

            # Rounded rectangular cross-section
            x = signed_power(c, exponent) * a
            y = signed_power(s, exponent) * b

            # Flatten the germinal side
            # (negative y side)
            if y < 0:
                y *= 0.78

            # Slightly flatten one lateral side
            x *= 1.0 - 0.08 * max(0, c)

            # Asymmetry
            x += center_x

            # Small longitudinal curvature
            z_local = z + 0.12 * np.sin(theta) * np.sin(np.pi * u)

            points.InsertNextPoint(x, y, z_local)

    # ------------------------------------------------
    # 2. Connect cross-sections
    # ------------------------------------------------

    for i in range(n_axial):

        for j in range(n_angular):

            j_next = (j + 1) % n_angular

            p0 = i * n_angular + j
            p1 = i * n_angular + j_next
            p2 = (i + 1) * n_angular + j_next
            p3 = (i + 1) * n_angular + j

            face = vtk.vtkQuad()

            face.GetPointIds().SetId(0, p0)
            face.GetPointIds().SetId(1, p1)
            face.GetPointIds().SetId(2, p2)
            face.GetPointIds().SetId(3, p3)

            faces.InsertNextCell(face)

    # ------------------------------------------------
    # 3. Close basal and crown ends
    # ------------------------------------------------

    # Basal cap
    basal = vtk.vtkPolygon()
    basal.GetPointIds().SetNumberOfIds(n_angular)

    for j in range(n_angular):
        basal.GetPointIds().SetId(j, n_angular - 1 - j)

    faces.InsertNextCell(basal)

    # Crown cap
    crown = vtk.vtkPolygon()
    crown.GetPointIds().SetNumberOfIds(n_angular)

    offset = n_axial * n_angular

    for j in range(n_angular):
        crown.GetPointIds().SetId(j, offset + j)

    faces.InsertNextCell(crown)

    # ------------------------------------------------
    # 4. Create polydata
    # ------------------------------------------------

    polydata = vtk.vtkPolyData()
    polydata.SetPoints(points)
    polydata.SetPolys(faces)

    # Calculate surface normals
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(polydata)
    normals.ConsistencyOn()
    normals.AutoOrientNormalsOn()
    normals.SplittingOff()
    normals.Update()

    return normals.GetOutput()


def visualize_maize_kernel():

    kernel = create_maize_kernel()

    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(kernel)

    actor = vtk.vtkActor()
    actor.SetMapper(mapper)

    actor.GetProperty().SetColor(0.91, 0.68, 0.22)
    actor.GetProperty().SetSpecular(0.25)
    actor.GetProperty().SetSpecularPower(25)

    renderer = vtk.vtkRenderer()
    renderer.SetBackground(0.16, 0.18, 0.22)
    renderer.AddActor(actor)

    window = vtk.vtkRenderWindow()
    window.AddRenderer(renderer)
    window.SetSize(1000, 800)
    window.SetWindowName("Maize Kernel")

    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(window)

    renderer.ResetCamera()

    camera = renderer.GetActiveCamera()
    camera.Azimuth(25)
    camera.Elevation(20)

    renderer.ResetCameraClippingRange()

    window.Render()
    interactor.Start()


if __name__ == "__main__":
    visualize_maize_kernel()
