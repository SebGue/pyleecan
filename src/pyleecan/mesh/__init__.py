"""Generated classes of the mesh sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.mesh import ElementMat``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.mesh.element_mat import ElementMat
    from pyleecan.mesh.fpgn_seg import FPGNSeg
    from pyleecan.mesh.fpgn_tri import FPGNTri
    from pyleecan.mesh.gauss_point import GaussPoint
    from pyleecan.mesh.mesh import Mesh
    from pyleecan.mesh.mesh_mat import MeshMat
    from pyleecan.mesh.mesh_solution import MeshSolution
    from pyleecan.mesh.mesh_vtk import MeshVTK
    from pyleecan.mesh.node_mat import NodeMat
    from pyleecan.mesh.ref_element import RefElement
    from pyleecan.mesh.ref_line3 import RefLine3
    from pyleecan.mesh.ref_quad4 import RefQuad4
    from pyleecan.mesh.ref_quad9 import RefQuad9
    from pyleecan.mesh.ref_segment_p1 import RefSegmentP1
    from pyleecan.mesh.ref_triangle3 import RefTriangle3
    from pyleecan.mesh.ref_triangle6 import RefTriangle6
    from pyleecan.mesh.scalar_product import ScalarProduct
    from pyleecan.mesh.scalar_product_l2 import ScalarProductL2
    from pyleecan.mesh.solution import Solution
    from pyleecan.mesh.solution_data import SolutionData
    from pyleecan.mesh.solution_mat import SolutionMat
    from pyleecan.mesh.solution_vector import SolutionVector

__all__ = [
    "ElementMat",
    "FPGNSeg",
    "FPGNTri",
    "GaussPoint",
    "Mesh",
    "MeshMat",
    "MeshSolution",
    "MeshVTK",
    "NodeMat",
    "RefElement",
    "RefLine3",
    "RefQuad4",
    "RefQuad9",
    "RefSegmentP1",
    "RefTriangle3",
    "RefTriangle6",
    "ScalarProduct",
    "ScalarProductL2",
    "Solution",
    "SolutionData",
    "SolutionMat",
    "SolutionVector",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "ElementMat": "element_mat",
        "FPGNSeg": "fpgn_seg",
        "FPGNTri": "fpgn_tri",
        "GaussPoint": "gauss_point",
        "Mesh": "mesh",
        "MeshMat": "mesh_mat",
        "MeshSolution": "mesh_solution",
        "MeshVTK": "mesh_vtk",
        "NodeMat": "node_mat",
        "RefElement": "ref_element",
        "RefLine3": "ref_line3",
        "RefQuad4": "ref_quad4",
        "RefQuad9": "ref_quad9",
        "RefSegmentP1": "ref_segment_p1",
        "RefTriangle3": "ref_triangle3",
        "RefTriangle6": "ref_triangle6",
        "ScalarProduct": "scalar_product",
        "ScalarProductL2": "scalar_product_l2",
        "Solution": "solution",
        "SolutionData": "solution_data",
        "SolutionMat": "solution_mat",
        "SolutionVector": "solution_vector",
    },
)
