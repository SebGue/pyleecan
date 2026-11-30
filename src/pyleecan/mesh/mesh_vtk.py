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
