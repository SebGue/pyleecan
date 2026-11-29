from typing import Literal

import numpy as np

from ....Classes_pydantic.mesh.element_mat import ElementMat
from ....Classes_pydantic.mesh.fpgn_seg import FPGNSeg
from ....Classes_pydantic.mesh.fpgn_tri import FPGNTri
from ....Classes_pydantic.mesh.mesh import Mesh
from ....Classes_pydantic.mesh.node_mat import NodeMat
from ....Classes_pydantic.mesh.ref_line3 import RefLine3
from ....Classes_pydantic.mesh.ref_quad9 import RefQuad9
from ....Classes_pydantic.mesh.ref_segment_p1 import RefSegmentP1
from ....Classes_pydantic.mesh.ref_triangle3 import RefTriangle3
from ....Classes_pydantic.mesh.scalar_product_l2 import ScalarProductL2


def convert(
    self,
    meshtype: Literal["MeshVTK", "MeshMat"] = "MeshMat",
    scale: float = 1.0,
) -> Mesh:
    """Convert this object to another type of Mesh object.

    Parameters
    ----------
    self : MeshVTK
        a MeshVTK object
    meshtype : str
        a type of Mesh object: MeshVTK or MeshMat
    scale : float
        scale factor

        Returns
    -------
    new_mesh : Mesh
        a Mesh object
    """

    if meshtype == "MeshVTK":
        new_mesh = self.copy()
        new_mesh.node.coordinate *= scale
    elif meshtype == "MeshMat":
        # Avoid circular import
        from ....Classes_pydantic.mesh.mesh_mat import MeshMat

        new_mesh = MeshMat(dimension=self.dimension)

        connect_all = self.get_element()[0]
        nodes = np.array(self.get_node_coordinate())
        nb_node = nodes.shape[0]

        new_mesh.node = NodeMat(
            coordinate=scale * nodes,
            nb_node=nb_node,
            indice=np.arange(nb_node),
        )

        min_indice = 0
        for key in connect_all:
            connect = connect_all[key]
            nb_element = connect.shape[0]
            indices = np.arange(min_indice, min_indice + nb_element)
            min_indice += nb_element

            if key == "line":
                new_mesh.element_dict["line"] = ElementMat(
                    nb_node_per_element=2,
                    connectivity=connect,
                    nb_element=nb_element,
                    indice=indices,
                    gauss_point=FPGNSeg(),
                    ref_element=RefSegmentP1(),
                    scalar_product=ScalarProductL2(),
                )
            elif key == "line3":
                new_mesh.element_dict["line3"] = ElementMat(
                    nb_node_per_element=3,
                    connectivity=connect,
                    nb_element=nb_element,
                    indice=indices,
                    ref_element=RefLine3(),
                    gauss_point=None,  # TODO
                )
            elif key == "triangle3":
                new_mesh.element_dict["triangle"] = ElementMat(
                    nb_node_per_element=3,
                    connectivity=connect,
                    nb_element=nb_element,
                    indice=indices,
                    gauss_point=FPGNTri(),
                    ref_element=RefTriangle3(),
                    scalar_product=ScalarProductL2(),
                )
            elif key == "quad9":
                new_mesh.element_dict["quad9"] = ElementMat(
                    nb_node_per_element=9,
                    connectivity=connect,
                    nb_element=nb_element,
                    indice=indices,
                    ref_element=RefQuad9(),
                )
    else:
        raise ValueError(
            f"Wrong meshtype value, expected MeshVTK or MeshMat, got {meshtype}."
        )

    return new_mesh
