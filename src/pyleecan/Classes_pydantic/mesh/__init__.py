"""Generated classes of the mesh sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.mesh import ElementMat``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .element_mat import ElementMat as ElementMat
    from .fpgn_seg import FPGNSeg as FPGNSeg
    from .fpgn_tri import FPGNTri as FPGNTri
    from .gauss_point import GaussPoint as GaussPoint
    from .mesh import Mesh as Mesh
    from .mesh_mat import MeshMat as MeshMat
    from .mesh_solution import MeshSolution as MeshSolution
    from .mesh_vtk import MeshVTK as MeshVTK
    from .node_mat import NodeMat as NodeMat
    from .ref_element import RefElement as RefElement
    from .ref_line_3 import RefLine3 as RefLine3
    from .ref_quad_4 import RefQuad4 as RefQuad4
    from .ref_quad_9 import RefQuad9 as RefQuad9
    from .ref_segment_p_1 import RefSegmentP1 as RefSegmentP1
    from .ref_triangle_3 import RefTriangle3 as RefTriangle3
    from .ref_triangle_6 import RefTriangle6 as RefTriangle6
    from .scalar_product import ScalarProduct as ScalarProduct
    from .scalar_product_l2 import ScalarProductL2 as ScalarProductL2
    from .solution import Solution as Solution
    from .solution_data import SolutionData as SolutionData
    from .solution_mat import SolutionMat as SolutionMat
    from .solution_vector import SolutionVector as SolutionVector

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
        "RefLine3": "ref_line_3",
        "RefQuad4": "ref_quad_4",
        "RefQuad9": "ref_quad_9",
        "RefSegmentP1": "ref_segment_p_1",
        "RefTriangle3": "ref_triangle_3",
        "RefTriangle6": "ref_triangle_6",
        "ScalarProduct": "scalar_product",
        "ScalarProductL2": "scalar_product_l2",
        "Solution": "solution",
        "SolutionData": "solution_data",
        "SolutionMat": "solution_mat",
        "SolutionVector": "solution_vector",
    },
)
