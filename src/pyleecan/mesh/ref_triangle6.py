"""Store triangle elements for 2D mesh."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan.mesh.ref_element import RefElement

if TYPE_CHECKING:
    import numpy as np


class RefTriangle6(RefElement):
    """Store triangle elements for 2D mesh

    Attributes
    ----------
    """

    def get_real_point(
        self, element_coordinate: np.ndarray, ref_pt: np.ndarray, nb_ref_pt: int = 1
    ) -> np.ndarray | None:
        """Return the coordinates in the element of a point in the reference element.

        Parameters
        ----------
        self : RefTriangle6
             a RefTriangle6 object
        element_coordinate : ndarray
            coordinate of the element
        ref_pt : ndarray
            ref point(s)
        nb_ref_pt : int
            nb of ref points

        Returns
        -------
        real_points : ndarray
            points coordinate

        """
        # TODO
        return None

    def get_ref_point(
        self, element_coordinate: np.ndarray, point: np.ndarray
    ) -> np.ndarray | None:
        """Return the coordinate of the equivalent point in the ref element

        Parameters
        ----------
        self : RefTriangle6
            a RefTriangle6 object
        element_coordinate : ndarray
            coordinates of the element
        point : ndarray
            coordinates of a point

            Returns
        -------
        pt1_ref : ndarray
            coordinates of the ref point
        """
        # TODO
        return None

    def grad_shape_function(self, point):
        """Return the gradient of linear shape functions in reference triangle for a given point"""
        # TODO
        return None

    def is_inside(
        self,
        element_coordinate: np.ndarray,
        point: np.ndarray,
        normal_t: np.ndarray | None = None,
    ) -> bool | None:
        """Check if a point is inside the element defined by its coordinates.

        Parameters
        ----------
        self : RefTriangle6
            a RefTriangle6 object
        element_coordinate : ndarray
            coordinates of the element
        point : ndarray
            coordinates of the checked point
        normal_t : ndarray
            (optional) element normal vector

        Returns
        -------
        is_inside: bool
            true if the point is inside the element

        """
        # TODO
        return None

    def jacobian(self, point, nodes):
        """Compute jacobian, jacobian determinant and jacobian derivatives for linear triangle.

        Parameters
        ----------
        point : ndarray
            Coordinates of the point in the reference element
        nodes : ndarray
            Coordinates of the nodes of the element

        Returns
        -------
        jacob, det_jacob : None, None
            Not implemented
        """
        # TODO
        return None, None

    def shape_function(self, points):
        """Return the values of linear shape functions in reference triangle for a given point"""
        # TODO
        return None, None
