    # -*- coding: utf-8 -*-

    import numpy as np


    def grad_shape_function(self, point: np.ndarray) -> np.ndarray:
        """Return the gradient of linear shape functions in reference triangle for a given point

        Parameters
        ----------
        point : np.ndarray
            point where to compute the shape functions gradient values

        Returns
        -------
        np.ndarray
            shape function gradient values
        """

        return np.array([[-1, 1, 0], [-1, 0, 1]], dtype=np.float64)
    # -*- coding: utf-8 -*-
    from typing import Optional, Tuple

    from numpy import dot, ndarray


    def is_inside(
        self, node: ndarray, point: ndarray, normal_t: Optional[ndarray] = None
    ) -> Tuple[bool, float, float]:
        """Check if a point is inside the element defined by the nodes.

        Parameters
        ----------
        self : RefTriangle3
            an RefTriangle3 object
        node : ndarray
            nodes of the element
        point : ndarray
            coordinates of the checked point
        normal_t : ndarray
            (optional) normal of another element

        Returns
        -------
        is_inside: bool
            true if the point is inside the element
        """
        point_ref = self.get_ref_point(node, point)
        s = point_ref[0]
        t = point_ref[1]
        a = s
        b = t
        c = 1 - s - t
        is_inside = (a > -self.epsilon) & (b > -self.epsilon) & (c > -self.epsilon)

        # Optional : Check that normals are almost aligned
        if normal_t is not None:
            normal_s = self.get_normal(node)
            scal_st = dot(normal_t[0:2], normal_s)
            is_colinear = abs(scal_st) > 1 - 2 * self.epsilon
            is_inside = is_inside & is_colinear

        return is_inside, a, b
    # -*- coding: utf-8 -*-

    from typing import Tuple

    import numpy as np


    def jacobian(
        self, point: np.ndarray, element_coordinate: np.ndarray
    ) -> Tuple[np.ndarray, float]:
        """Compute jacobian, jacobian determinant and jacobian derivatives for linear triangle.

        Parameters
        ----------
        point: ndarray
            coordinates of the point where the jabobian is computed
        element_coordinate: ndarray
            coordinates of the element

        Returns
        -------

        """

        grad_func = self.grad_shape_function(point)
        jacob = np.dot(grad_func, element_coordinate[:, :2])
        det_jacob = np.linalg.det(jacob)

        return jacob, det_jacob
    # -*- coding: utf-8 -*-

    from typing import Tuple

    import numpy as np


    def shape_function(self, points: np.ndarray) -> Tuple[np.ndarray, int]:
        """Return the values of linear shape functions in reference triangle for a given point"""
        if points.ndim == 1:
            points = points.reshape(1, -1)

        nb_shape_func = 3
        values = np.zeros([points.shape[0], 1, nb_shape_func], dtype=float)
        # TODO this implementation assumes that the points are contained in the same z plane
        for i, (x, y) in enumerate(points[:, :2]):
            values[i, 0, 0] = 1 - x - y
            values[i, 0, 1] = x
            values[i, 0, 2] = y

        return values, nb_shape_func
