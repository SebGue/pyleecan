# -*- coding: utf-8 -*-

# TODO: debug mesh with mix of elements (not handled in pyuff)

from os.path import basename, join, splitext

import pytest

from pyleecan.import_data.import_mesh_mat import ImportMeshMat
from pyleecan.mesh.mesh_solution import MeshSolution
from tests._test_paths import TEST_DIR


list_param = [
    {
        "path": "data/mesh/mesh_test_quad_consecutive.unv",
        "n_points": 8,
        "element_types": ["quad"],
        "n_elements": [6],
    },
    {
        "path": "data/mesh/mesh_test_quad.unv",
        "n_points": 8,
        "element_types": ["quad"],
        "n_elements": [6],
    },
    {
        "path": "data/mesh/mesh_test_tri.unv",
        "n_points": 4,
        "element_types": ["triangle"],
        "n_elements": [4],
    },
    {
        "path": "data/mesh/mesh_test_mixte.unv",
        "n_points": 5,
        "element_types": ["triangle", "quad"],
        "n_elements": [3, 1],
    },
    {
        "path": "data/mesh/mesh_test_quad_set82.unv",
    },
]


@pytest.mark.parametrize(
    "unv_file",
    list_param,
)
def test_import_mesh_unv(unv_file, tmp_path):
    """Check that .unv file are correctly imported"""

    test_obj = ImportMeshMat(
        file_path=join(TEST_DIR, unv_file["path"]),
    )
    mesh = test_obj.get_data()

    meshsol = MeshSolution(dimension=3)
    meshsol.mesh = mesh
    meshsol.plot_mesh(
        save_path=join(tmp_path, splitext(basename(unv_file["path"]))[0] + ".png"),
        is_show_axes=True,
        is_show_fig=False,
    )
