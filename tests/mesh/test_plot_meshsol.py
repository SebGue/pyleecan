import numpy as np
import pytest

from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.mesh.element_mat import ElementMat
from pyleecan.mesh.mesh_mat import MeshMat
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.node_mat import NodeMat
from pyleecan.mesh.solution_vector import SolutionVector
from pyleecan.scidatatool.vector_field import VectorField
from tests._test_paths import save_plot_path as save_path


def _gen_mesh_solution():
    mesh = MeshMat(dimension=3)
    mesh.node = NodeMat()
    mesh.node.add_node([1, 0, -1])
    mesh.node.add_node([0.707, 0.707, -1])
    mesh.node.add_node([0, 1, -1])
    mesh.node.add_node([-0.707, 0.707, -1])
    mesh.node.add_node([-1, 0, -1])
    mesh.node.add_node([-0.707, -0.707, -1])
    mesh.node.add_node([0, -1, -1])
    mesh.node.add_node([0.707, -0.707, -1])
    mesh.node.add_node([1, 0, 1])
    mesh.node.add_node([0.707, 0.707, 1])
    mesh.node.add_node([0, 1, 1])
    mesh.node.add_node([-0.707, 0.707, 1])
    mesh.node.add_node([-1, 0, 1])
    mesh.node.add_node([-0.707, -0.707, 1])
    mesh.node.add_node([0, -1, 1])
    mesh.node.add_node([0.707, -0.707, 1])

    mesh.element_dict["quad"] = ElementMat(nb_node_per_element=4)
    mesh.add_element([0, 8, 9, 1], "quad")
    mesh.add_element([1, 9, 10, 2], "quad")
    mesh.add_element([2, 10, 11, 3], "quad")
    mesh.add_element([3, 11, 12, 4], "quad")
    mesh.add_element([4, 12, 13, 5], "quad")
    mesh.add_element([5, 13, 14, 6], "quad")
    mesh.add_element([6, 14, 15, 7], "quad")
    mesh.add_element([7, 15, 8, 0], "quad")
    mesh.element_dict["quad"].indice = np.array([1, 2, 3, 4, 5, 6, 7, 8])

    alpha = np.arange(8) * 2 * np.pi / 8
    k = -2
    field = np.exp(1j * k * alpha)
    field = np.hstack((field.T, field.T))
    Indice = DataLinspace(
        name="indice",
        initial=0,
        final=15,
        number=16,
    )
    field_rad = DataFreq(
        name="Radial field",
        unit="",
        symbol="F_{rad}",
        axes=[Indice],
        values=field,
    )
    field_circ = DataFreq(
        name="Circ. field",
        unit="",
        symbol="F_{circ}",
        axes=[Indice],
        values=field,
    )
    components = {}
    components["radial"] = field_rad
    components["tangential"] = field_circ
    vectorfield = VectorField(
        name="Field",
        symbol="F",
        components=components,
    )
    solution = SolutionVector(
        field=vectorfield,
        label="Field",
    )
    return mesh, solution


@pytest.fixture
def gen_mesh_solution():
    return _gen_mesh_solution()


@pytest.mark.parametrize("is_3D", [False, True])
def test_cylindrical_components(gen_mesh_solution, is_3D):
    """Radial and normal fields of radial and circumferential components"""
    mesh, solution = gen_mesh_solution
    components = solution.field.components
    radial = components["radial"].values
    components["tangential"].values = 3 * radial
    if is_3D:
        components["axial"] = components["radial"].model_copy(deep=True)
        components["axial"].values = 5 * radial
        solution.dimension = 3
    MSol = MeshSolution(
        mesh=mesh, solution_dict={solution.label: solution}, dimension=3
    )
    args = ["indice", "components"]
    np.testing.assert_allclose(
        MSol.get_field(*args, label="Field", is_radial=True).ravel(), radial
    )
    # Vertical cylinder: the normals are radial, inwards or outwards
    normal = MSol.get_field(*args, label="Field", is_normal=True).ravel()
    np.testing.assert_allclose(np.abs(normal), np.abs(radial), rtol=1e-3)
    # Cartesian
    phi = np.tile(np.arange(8) * np.pi / 4, 2)
    field = MSol.get_field(*args, label="Field")
    np.testing.assert_allclose(
        field[:, 0], radial * (np.cos(phi) - 3 * np.sin(phi)), atol=1e-12
    )
    assert field.shape == (16, 3 if is_3D else 2)
    if is_3D:
        np.testing.assert_allclose(field[:, 2], 5 * radial)


def test_plot_glyph(gen_mesh_solution):
    mesh, solution = gen_mesh_solution
    MSol = MeshSolution(
        mesh=mesh,
        solution_dict={solution.label: solution},
        dimension=3,
    )
    MSol.plot_glyph(
        is_show_fig=False,
        is_point_arrow=True,
        save_path=save_path + "/plot_glyph.png",
    )


def test_plot_glyph_animated(gen_mesh_solution):
    mesh, solution = gen_mesh_solution
    MSol = MeshSolution(
        mesh=mesh,
        solution_dict={solution.label: solution},
        dimension=3,
    )
    MSol.plot_glyph(
        is_point_arrow=True,
        save_path=save_path + "/plot_glyph_animated.gif",
        is_animated=True,
    )


def test_plot_deflection(gen_mesh_solution):
    mesh, solution = gen_mesh_solution
    MSol = MeshSolution(
        mesh=mesh,
        solution_dict={solution.label: solution},
        dimension=3,
    )
    MSol.plot_deflection(
        save_path=save_path + "/plot_deflection_animated.png",
    )


def test_plot_deflection_animated(gen_mesh_solution):
    mesh, solution = gen_mesh_solution
    MSol = MeshSolution(
        mesh=mesh,
        solution_dict={solution.label: solution},
        dimension=3,
    )
    MSol.plot_deflection(
        save_path=save_path + "/plot_deflection_animated.gif",
        is_animated=True,
    )


if __name__ == "__main__":
    mesh_solution = _gen_mesh_solution()
    test_plot_glyph(mesh_solution)
    test_plot_glyph_animated(mesh_solution)
    test_plot_deflection(mesh_solution)
    test_plot_deflection_animated(mesh_solution)
