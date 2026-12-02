"""Step 6 review of mesh and simulation: bugs found by ty."""

import numpy as np
import pytest

from pyleecan._core.incomplete import incomplete_object
from pyleecan.mesh.element_mat import ElementMat
from pyleecan.mesh.mesh_mat import MeshMat
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.node_mat import NodeMat
from pyleecan.mesh.ref_triangle3 import RefTriangle3
from pyleecan.mesh.solution_mat import SolutionMat
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.input_force import InputForce
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.slice_model import SliceModel


@pytest.fixture
def mesh():
    mesh = MeshMat(dimension=2)
    mesh.element_dict["triangle"] = ElementMat(
        nb_node_per_element=3,
        connectivity=np.array([[0, 1, 2], [1, 3, 2]]),
        nb_element=2,
        indice=np.array([0, 1]),
        ref_element=RefTriangle3(epsilon=1e-9),
    )
    mesh.node = NodeMat(
        coordinate=np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]),
        nb_node=4,
        indice=np.arange(4),
    )
    return mesh


def test_area(mesh):
    mesh.node.coordinate = mesh.node.coordinate[:, :2]
    assert mesh.get_element_area() == pytest.approx([0.5, 0.5])
    mesh.element_dict["triangle"].ref_element = None
    mesh.get_element_area()  # Logged, no error


def test_scale(mesh):
    assert mesh.convert(meshtype="MeshMat", scale=2).node.coordinate.max() == 2
    vtk = mesh.convert(meshtype="MeshVTK", scale=1)
    scaled = vtk.convert(meshtype="MeshVTK", scale=2)
    assert scaled.get_node_coordinate().max() == 2
    assert vtk.get_node_coordinate().max() == 1


def test_replace_solution(mesh):
    """Infinite recursion before"""
    first = SolutionMat(label="B", field=np.zeros(4))
    second = SolutionMat(label="B", field=np.ones(4))
    meshsol = MeshSolution(mesh=mesh, solution_dict={"B": first})
    meshsol["B"] = second
    assert meshsol["B"].field.tolist() == [1, 1, 1, 1]
    meshsol.replace_solution(first)
    assert meshsol["B"].field.tolist() == [0, 0, 0, 0]


def test_needed():
    with pytest.raises(ValueError, match="You must set mesh"):
        incomplete_object(MeshSolution, mesh=None).needed_mesh()
    with pytest.raises(ValueError, match="You must set OP"):
        InputCurrent(OP=None).needed_OP()
    op = OPdq(N0=1000)
    assert InputCurrent(OP=op).needed_OP() is op


def test_plot_slice_model():
    """SliceModel.comp_pattern does not exist"""
    model = SliceModel(z_list=[0, 1], angle_rotor=np.array([0, 0.1]))
    model.plot(is_show_fig=False)


def test_input_force():
    with pytest.raises(NotImplementedError):
        InputForce().gen_input(simu=None, output=None)
