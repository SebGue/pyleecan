    # -*- coding: utf-8 -*-

    import numpy as np


    def get_normal(self, element_coordinate: np.ndarray) -> np.ndarray:
        """Return the normal vector.

        Parameters
        ----------
        self : RefSegmentP1
            a RefSegmentP1 object
        element_coordinate : ndarray
            coordinates of the element

        Returns
        -------
        normal: ndarray
            Normal coordinate
        """

        t = element_coordinate[0, :] - element_coordinate[1, :]
        n = np.cross([t[0], t[1], 0], [0, 0, 1])[0:2]
        n = n / np.linalg.norm(n)

        return n
    # -*- coding: utf-8 -*-

    import numpy as np


    def get_real_point(
        self, element_coordinate: np.ndarray, ref_pt: np.ndarray, nb_ref_pt: int = 1
    ) -> np.ndarray:
        """Return the coordinates in the element of a point in the reference element.

        Parameters
        ----------
        self : RefElement
             an RefElement object
        element_coordinate : ndarray
            coordinates of the element
        ref_pt : ndarray
            ref point(s)
        nb_ref_pt : int
            nb of ref points

        Returns
        -------
        real_points : ndarray
            points coordinate

        """

        real_points = np.zeros((nb_ref_pt, 2))

        for ii in range(nb_ref_pt):
            if nb_ref_pt == 1:
                s = ref_pt[0]
            else:
                s = ref_pt[ii, 0]

            length = 2
            s = (s + 1) / length
            real_points[ii, :] = element_coordinate[0, :] + s * (
                element_coordinate[1, :] - element_coordinate[0, :]
            )

        return real_points
    # -*- coding: utf-8 -*-

    import numpy as np


    def get_ref_point(
        self, element_coordinate: np.ndarray, point: np.ndarray
    ) -> np.ndarray:
        """Return the coordinate of the equivalent point in the ref element (-1,0) -- (1,0)

        Parameters
        ----------
        self : RefSegmentP1
            a RefSegmentP1 object
        element_coordinate : ndarray
            coordinates of the element
        point : ndarray
            coordinates of a point

            Returns
        -------
        pt1_ref : ndarray
            coordinates of the ref point
        """

        # Coordinate of the element node shift to the origin
        elem_node_origin = element_coordinate[1] - element_coordinate[0]

        # Compute angle and norm of the element
        elem_lenght = np.linalg.norm(elem_node_origin)
        elem_angle = np.arctan2(elem_node_origin[1], elem_node_origin[0])

        # Create rotation matrix to rotate the element on the x-axis
        mat_rot = np.array(
            [
                [np.cos(elem_angle), np.sin(elem_angle)],
                [-np.sin(elem_angle), np.cos(elem_angle)],
            ]
        )

        # ref_elem_node =  np.dot(mat_rot, elem_node_origin) / elem_lenght

        # Assume that the element is in the same plane with constant z
        point_in_ref_elem = (
            np.dot(mat_rot, point[:2] - element_coordinate[0]) / elem_lenght
        )  # (0,0) -- (1,0)
        point_in_ref_elem[0] *= 2  # (0,0) -- (2,0)
        point_in_ref_elem[0] -= 1  # (-1,0) -- (1,0)

        return point_in_ref_elem
    # -*- coding: utf-8 -*-

    import numpy as np


    def grad_shape_function(self, points: np.ndarray):
        """Return the values of linear shape functions in reference triangle for a given point"""

        values = np.zeros([2, 2], dtype=float)
        [x, y] = points
        if (x >= -1) and (x <= 1):
            values[0, 0] = -1 / 2
            values[0, 1] = 1 / 2

        return values
