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
