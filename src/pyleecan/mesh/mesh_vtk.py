    # -*- coding: utf-8 -*-
    from typing import Literal

    from numpy import arange, array

    from ....Classes.ElementMat import ElementMat
    from ....Classes.FPGNSeg import FPGNSeg
    from ....Classes.FPGNTri import FPGNTri
    from ....Classes.Mesh import Mesh
    from ....Classes.NodeMat import NodeMat
    from ....Classes.RefLine3 import RefLine3
    from ....Classes.RefQuad9 import RefQuad9
    from ....Classes.RefSegmentP1 import RefSegmentP1
    from ....Classes.RefTriangle3 import RefTriangle3
    from ....Classes.ScalarProductL2 import ScalarProductL2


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
            from ....Classes.MeshMat import MeshMat

            new_mesh = MeshMat(dimension=self.dimension)

            connect_all = self.get_element()[0]
            nodes = array(self.get_node_coordinate())
            nb_node = nodes.shape[0]

            new_mesh.node = NodeMat(
                coordinate=scale * nodes,
                nb_node=nb_node,
                indice=arange(nb_node),
            )

            min_indice = 0
            for key in connect_all:
                connect = connect_all[key]
                nb_element = connect.shape[0]
                indices = arange(min_indice, min_indice + nb_element)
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
    # -*- coding: utf-8 -*-

    import numpy as np
    import pyvista as pv


    def get_element(self, indices=None):
        """Return the elements (connectivities).

        Parameters
        ----------
        self : MeshVTK
            a MeshVTK object
        indices : list
            list of the points to extract (optional)

        Returns
        -------
        dict_connectivity: dict[str, ndarray]
            Dict of connectivity with element names as keys
        nb_element: int
            Number of element in the connectivity
        dict_index: dict
            When apply get_element on a MeshMat :
                Dict of the element element_indices for each ElementMat.
            Not use here, because it as any meanings for a MeshVTK

        """
        # Extract mesh
        mesh = self.get_mesh_pv(indices=indices)

        pv_to_str = {
            pv.CellType.TRIANGLE: "triangle",
            pv.CellType.QUAD: "quad",
            pv.CellType.QUADRATIC_EDGE: "line3",
            pv.CellType.BIQUADRATIC_QUAD: "quad9",
        }

        # Initialize the element dictionary with the keys
        elements = {pv_to_str[cell_type]: [] for cell_type in np.unique(mesh.celltypes)}

        # Get the connectivity of each element
        for cell_type, start_offset, end_offset in zip(
            mesh.celltypes, mesh.offset[:-1], mesh.offset[1:]
        ):
            nodes_indice = mesh.cell_connectivity[start_offset:end_offset]
            elements[pv_to_str[cell_type]].append(nodes_indice)

        # Convert a list of 1D-ndarray into a 2D-ndarray
        for key, value in elements.items():
            elements[key] = np.array(value)

        return elements, mesh.n_cells, {}
    # -*- coding: utf-8 -*-


    def get_element_area(self, indices=None):
        """Return the area of the elements on the outer surface.

        Parameters
        ----------
        self : MeshVTK
            a MeshVTK object
        indices : list
            list of the points to extract (optional)

        Returns
        -------
        areas: ndarray
            Area of the elements
        """

        surf = self.get_surf(indices=indices)

        return surf.compute_element_sizes(area=True)["Area"]
    # -*- coding: utf-8 -*-

    import pyvista as pv
    from meshio import read
    import numpy as np


    def get_mesh_pv(self, indices=None):
        """Return the pyvista mesh object (or submesh).

        Parameters
        ----------
        self : MeshVTK
            a MeshVTK object
        indices : list
            list of the points to extract (optional)

        Returns
        -------
        mesh : pyvista.core.pointset.UnstructuredGrid
            a pyvista UnstructuredGrid object
        """

        # Already available => Return
        if self.mesh is not None:
            # Extract submesh
            if indices is not None:
                mesh = self.mesh
                mesh["mask"] = np.zeros(mesh.points.shape)
                mesh["mask"][indices] = 1
                mesh.set_active_scalars("mask")
                thresh = mesh.threshold(1)
                mesh = thresh
            else:
                mesh = self.mesh
            return mesh

        # Read mesh file
        else:
            if self.format != "vtk" and self.format != "vtu":
                # Write vtk files with meshio
                # in case replace whitespace in point data keys since vtk doesn't like it
                mesh = read(self.get_path(name=self.name, file_format=self.format))
                mesh.point_data = {
                    k.replace(" ", "_"): v for k, v in mesh.point_data.items()
                }
                mesh.write(self.get_path())
                use_this_format = "vtk"
            else:
                use_this_format = self.format

            # Read .vtk file with pyvista
            mesh = pv.read(self.get_path(name=self.name, file_format=use_this_format))

            # Extract submesh
            if indices is not None:
                mesh = mesh.extract_points(indices)

            if self.is_pyvista_mesh:
                self.mesh = mesh

            return mesh
