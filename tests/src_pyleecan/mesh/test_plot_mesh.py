# -*- coding: utf-8 -*-


from pyleecan.mesh.element_mat import ElementMat
from pyleecan.mesh.mesh_mat import MeshMat
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.node_mat import NodeMat


def test_plot_mesh(tmp_path):
    mesh = MeshMat(dimension=3)
    mesh.node = NodeMat()
    mesh.node.add_node([0, 0, 0])
    mesh.node.add_node([0, 1, 0])
    mesh.node.add_node([1, 0, 0])
    mesh.node.add_node([1, 1, 0])
    mesh.node.add_node([2, 1, 0])

    mesh.element_dict["triangle"] = ElementMat(nb_node_per_element=3)
    mesh.add_element([0, 1, 2], "triangle")
    mesh.add_element([1, 2, 3], "triangle")
    mesh.add_element([2, 3, 4], "triangle")

    MSol = MeshSolution(mesh=mesh)

    MSol.plot_mesh(is_show_fig=False, save_path=tmp_path / "plot_mesh.png")
