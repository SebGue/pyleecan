    # -*- coding: utf-8 -*-
    import numpy as np
    from typing import Optional
    from numpy.typing import ArrayLike


    def get_node_coordinate(self, indices: Optional[ArrayLike] = None) -> np.ndarray:
        """Return the coordinates of the node with provided indices.
        If indices is not specified, returns every node coordinates

        Parameters
        ----------
        indices : Optional[ArrayLike], optional
            Indices of the targeted nodes. If None, return all.

        Returns
        -------
        np.ndarray
            nodes coordinates
        """

        mesh = self.get_mesh_pv(indices=indices)

        return mesh.points
    # -*- coding: utf-8 -*-


    def get_normals(self, indices=None, loc="center"):
        """Return the array of the normals coordinates.

        Parameters
        ----------
        self : MeshVTK
            a MeshVTK object
        indices : list
            list of the points to extract (optional)
        loc : str
            localization of the normals ("center" or "point")

        Returns
        -------
        normals: ndarray
            Normals coordinates
        """

        # Get surfaces
        surf = self.get_surf()

        if loc == "center":
            normals = surf.cell_normals

        elif loc == "point":
            if self.node_normals is None:
                self.surf.compute_normals(
                    cell_normals=False, point_normals=True, inplace=True
                )

                self.node_normals = self.surf["Normals"]

            normals = self.node_normals

        if indices is None:
            return normals

        else:
            return normals[indices, :]
    from os.path import join
    from ....definitions import RESULT_DIR


    def get_path(self, name=None, file_format="vtk"):
        """return the path to the file to save the mesh

        Parameters
        ----------
        self : MeshVTK
            MeshVTK Object
        name : str
            Name of the file to use (None: use self.name)
        file_format : str
            extension of the file to use

        Returns
        -------
        path : str
            Full path to the mesh file
        """

        if self.path is None:
            self.path = RESULT_DIR

        if name is None:
            filename = self.name + "." + file_format
        else:
            filename = name + "." + file_format

        return join(self.path, filename).replace("\\", "/")
    # -*- coding: utf-8 -*-


    def get_surf(self, indices=None):
        """Return the surf object if it was already extracted, or extracts it from the mesh.

        Parameters
        ----------
        self : MeshVTK
            a MeshVTK object
        indices : list
            list of the points to extract (optional)

        Returns
        -------
        surf : pyvista.core.pointset.PolyData
            a pyvista polydata object
        """

        # Already available => Return
        if self.surf is not None:
            # Extract subsurface
            if indices is not None:
                surf = self.surf.extract_geometry(indices)
            else:
                surf = self.surf
            return surf

        # Extract the outer surface of the mesh
        else:
            mesh = self.get_mesh_pv(indices=indices)
            surf = mesh.extract_geometry()

            if self.is_vtk_surf:
                surf.save(self.surf_path + "/" + self.surf_name + ".vtk")

            self.surf = surf

            return surf
