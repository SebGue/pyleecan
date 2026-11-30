    # -*- coding: utf-8 -*-
    from numpy import abs, array, ndarray, newaxis


    def get_element_area(self, element_coordinate: ndarray) -> ndarray:
        """Return the area of the elements.
        https://en.wikipedia.org/wiki/Shoelace_formula

        Parameters
        ----------
        self : RefTriangle3
            a RefTriangle3 object
        element_coordinate : list or array
            the elements coordinates

        Returns
        -------
        area: array
            area of the elements
        """
        if isinstance(element_coordinate, list):
            element_coordinate = array(element_coordinate)

        if element_coordinate.shape[-1] == 2:  # 2D - case
            if len(element_coordinate.shape) == 2:  # only one indice -> adapt array shape
                element_coordinate = element_coordinate[newaxis, :, :]

            a = element_coordinate[:, 0, 0] - element_coordinate[:, 1, 0]  # x1 - x2
            b = element_coordinate[:, 0, 1] - element_coordinate[:, 2, 1]  # y1 - y3
            c = element_coordinate[:, 0, 0] - element_coordinate[:, 2, 0]  # x1 - x3
            d = element_coordinate[:, 0, 1] - element_coordinate[:, 1, 1]  # y1 - y2

        area = 1 / 2 * abs(a * b - c * d)

        return area
    # -*- coding: utf-8 -*-
    import numpy as np


    def get_normal(self, element_coordinate: np.ndarray) -> np.ndarray:
        """Return the array of the normals coordinates.

        Parameters
        ----------
        element_coordinate : ndarray
            Coordinate of the element

        Returns
        -------
        normal : ndarray
            Normal vectors

        Raises
        ------
        NotImplementedError
            RefTriangle3.get_normal is not implemented.
        """

        # u1 = element_coordinate[1, :] - element_coordinate[0, :]
        # u2 = element_coordinate[2, :] - element_coordinate[0, :]
        # n = np.cross(u1, u2)
        # n = n / np.linalg.norm(n)
        raise NotImplementedError("RefTriangle3.get_normal is not implemented.")
    # -*- coding: utf-8 -*-

    import numpy as np


    def get_real_point(
        self, element_coordinate: np.ndarray, ref_pt: np.ndarray, nb_ref_pt: int = 1
    ) -> np.ndarray:
        """Return the coordinates in the element of a point in the reference element.

        Parameters
        ----------
        self : RefTriangle3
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

        vert = element_coordinate[:, 0:2]
        real_points = np.zeros((nb_ref_pt, 2))

        for ii in range(nb_ref_pt):
            if nb_ref_pt == 1:
                pt = ref_pt
            else:
                pt = ref_pt[ii, :]

            [jacob, detJ] = self.jacobian(pt, vert)
            real_points[ii, :] = np.array(vert[0, :] + np.dot(pt, jacob), dtype=float)

        return real_points
    # -*- coding: utf-8 -*-

    import numpy as np


    def get_ref_point(
        self, element_coordinate: np.ndarray, point: np.ndarray
    ) -> np.ndarray:
        """Return the coordinate of the equivalent point in the ref element

        Parameters
        ----------
        self : RefTriangle3
            a RefTriangle3 object
        element_coordinate : ndarray
            coordinates of the element
        point : ndarray
            coordinates of a point

            Returns
        -------
        pt1_ref : ndarray
            coordinates of the ref point
        """

        jacob, _ = self.jacobian(point, element_coordinate)
        inv_jacob = np.linalg.inv(jacob)
        point_ref = np.dot((point - element_coordinate[0, :]), inv_jacob)

        return point_ref
