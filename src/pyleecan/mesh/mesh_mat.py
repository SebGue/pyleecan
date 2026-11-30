    # -*- coding: utf-8 -*-
    from typing import Optional

    from numpy.typing import ArrayLike


    def get_node_indice(self, coordinates: Optional[ArrayLike] = None) -> ArrayLike:
        """Return a matrix of nodes coordinates.

        Parameters
        ----------
        self : Mesh
            an Mesh object
        coordinates: ndarray
            nodes coordinates

        Returns
        -------
        indices : ndarray
            nodes indices

        """

        if coordinates is None:
            return self.node.get_indice()
        else:
            raise NotImplementedError("Providing coordinates is not supported yet.")
    # -*- coding: utf-8 -*-
    from itertools import combinations

    import numpy as np

    from ....Classes.ElementMat import ElementMat
    from ....Classes.FPGNSeg import FPGNSeg
    from ....Classes.RefSegmentP1 import RefSegmentP1


    def interface(self, other_mesh: "MeshMat") -> "MeshMat":
        """Define a MeshMat object corresponding to the exact intersection between two meshes (nodes must be in both meshes).

        Parameters
        ----------
        self : MeshMat
            a Mesh object
        other_mesh : Mesh
            an other Mesh object

            Returns
        -------
        """

        # Dynamic import
        new_mesh = self.copy()
        new_mesh._is_renum = True

        new_mesh.element_dict = {
            "line": ElementMat(
                nb_node_per_element=2, gauss_point=FPGNSeg(), ref_element=RefSegmentP1()
            )
        }

        for key in self.element_dict:
            # Developer info: IDK if this code works with other than triangle elements. To be checked.
            if self.element_dict[key].nb_node_per_element == 3:  # Triangle case
                connect = self.element_dict[key].get_connectivity()
                connect2 = other_mesh.element_dict[key].get_connectivity()

                nb_elem_mesh1 = self.element_dict[key].nb_node_per_element
                nb_elem_mesh2 = other_mesh.element_dict[key].nb_node_per_element

                nodes_tags = np.unique(connect)
                other_nodes_tags = np.unique(connect2)

                # Find the nodes on the interface (they are in both in and out)
                interface_nodes_tags = np.intersect1d(nodes_tags, other_nodes_tags)

                # Extract elements which may belong to the interface
                is_interface_node_mesh1 = np.isin(connect, interface_nodes_tags)
                is_interface_node_mesh2 = np.isin(connect2, interface_nodes_tags)
                idx_elem_mesh1 = np.nonzero(is_interface_node_mesh1.sum(axis=1) >= 2)
                idx_elem_mesh2 = np.nonzero(is_interface_node_mesh2.sum(axis=1) >= 2)

                element_mesh1 = connect[idx_elem_mesh1]
                element_mesh2 = connect2[idx_elem_mesh2]

                # Compute the edges connectivity of the selected elements by extracting
                # (node[0],node[1]), (node[1],node[2]), ..., (node[-2],node[-1]), (node[-1], node[0])
                line_connect_mesh1 = np.vstack(
                    [
                        *[element_mesh1[:, k : k + 2] for k in range(nb_elem_mesh1 - 1)],
                        element_mesh1[:, (-1, 0)],
                    ]
                )
                line_connect_mesh2 = np.vstack(
                    [
                        *[element_mesh2[:, k : k + 2] for k in range(nb_elem_mesh2 - 1)],
                        element_mesh2[:, (-1, 0)],
                    ]
                )

                # Iterate on mesh1 lines to check if the edge is also in mesh2
                for line in line_connect_mesh1:
                    if np.any(np.all(np.isin(line_connect_mesh2, line), axis=1)):
                        new_mesh.add_element(line, "line")

        return new_mesh
    # -*- coding: utf-8 -*-
    import copy

    import numpy as np

    from ....Classes.ElementMat import ElementMat


    def renum(self):
        """Restart point indices from 0, and update connectivity. Indices of elements stay the same.

        Parameters
        ----------
        self : MeshMat
            an Mesh object
        """

        if self._is_renum:
            coord_init = self.get_node_coordinate()
            node_indice = self.get_node_indice()
            connect_dict, *_ = self.get_element()

            if max(node_indice) != len(node_indice) - 1:
                connect_dict, *_ = self.get_element()

                nb_node_new = len(node_indice)
                node_indice_new = np.linspace(0, nb_node_new - 1, nb_node_new, dtype=int)
                connect_dict_new = copy.deepcopy(connect_dict)
                for inode in range(nb_node_new):
                    for key in connect_dict:
                        connect_dict_new[key][connect_dict[key] == node_indice[inode]] = (
                            node_indice_new[inode]
                        )

                self.node.indice = node_indice_new

                for key in connect_dict:
                    self.element_dict[key] = ElementMat(
                        connectivity=connect_dict_new[key],
                        nb_element=len(connect_dict_new[key]),
                        nb_node_per_element=self.element_dict[key].nb_node_per_element,
                        indice=self.element_dict[key].indice,
                        ref_element=self.element_dict[key].ref_element,
                        gauss_point=self.element_dict[key].gauss_point,
                        scalar_product=self.element_dict[key].scalar_product,
                    )

            if len(coord_init) != len(node_indice):
                self.clear_node()

            self._is_renum = False
    import os
    from ....Functions.GUI.log_error import log_error


    def save_vtk(self, save_path):
        """Save mesh to a .vtk file

        Parameters
        ----------
        self : Mesh
            an Mesh object
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None

        """
        # Check if extension file is .vtk
        save_path_L = save_path.split(".")
        if len(save_path_L) == 1:
            save_path = f"{save_path_L[0]}.vtk"
        else:
            if save_path_L[-1] != "vtk":
                err_msg = f"Error save path extension is not .vtk"
                log_error(
                    self,
                    err_msg,
                    self.get_logger(),
                    is_popup=False,
                    is_warning=False,
                )

        # Check if save_path exist
        save_path_2 = os.path.dirname(save_path)

        if not os.path.isdir(save_path_2):
            raise Exception(
                f"Error while saving mesh to vtk, save path doesn't exist: {save_path}"
            )
        self.get_mesh_pv().save(save_path)
