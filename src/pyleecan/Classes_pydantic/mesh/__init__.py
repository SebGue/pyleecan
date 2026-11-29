"""Generated classes of the mesh sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.mesh import ElementMat``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.mesh.element_mat import ElementMat as ElementMat
    from pyleecan.Classes_pydantic.mesh.fpgn_seg import FPGNSeg as FPGNSeg
    from pyleecan.Classes_pydantic.mesh.fpgn_tri import FPGNTri as FPGNTri
    from pyleecan.Classes_pydantic.mesh.gauss_point import GaussPoint as GaussPoint
    from pyleecan.Classes_pydantic.mesh.mesh import Mesh as Mesh
    from pyleecan.Classes_pydantic.mesh.mesh_mat import MeshMat as MeshMat
    from pyleecan.Classes_pydantic.mesh.mesh_solution import MeshSolution as MeshSolution
    from pyleecan.Classes_pydantic.mesh.mesh_vtk import MeshVTK as MeshVTK
    from pyleecan.Classes_pydantic.mesh.node_mat import NodeMat as NodeMat
    from pyleecan.Classes_pydantic.mesh.ref_element import RefElement as RefElement
    from pyleecan.Classes_pydantic.mesh.ref_line3 import RefLine3 as RefLine3
    from pyleecan.Classes_pydantic.mesh.ref_quad4 import RefQuad4 as RefQuad4
    from pyleecan.Classes_pydantic.mesh.ref_quad9 import RefQuad9 as RefQuad9
    from pyleecan.Classes_pydantic.mesh.ref_segment_p1 import RefSegmentP1 as RefSegmentP1
    from pyleecan.Classes_pydantic.mesh.ref_triangle3 import RefTriangle3 as RefTriangle3
    from pyleecan.Classes_pydantic.mesh.ref_triangle6 import RefTriangle6 as RefTriangle6
    from pyleecan.Classes_pydantic.mesh.scalar_product import ScalarProduct as ScalarProduct
    from pyleecan.Classes_pydantic.mesh.scalar_product_l2 import ScalarProductL2 as ScalarProductL2
    from pyleecan.Classes_pydantic.mesh.solution import Solution as Solution
    from pyleecan.Classes_pydantic.mesh.solution_data import SolutionData as SolutionData
    from pyleecan.Classes_pydantic.mesh.solution_mat import SolutionMat as SolutionMat
    from pyleecan.Classes_pydantic.mesh.solution_vector import SolutionVector as SolutionVector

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
