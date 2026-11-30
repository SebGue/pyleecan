    from ....Methods.Geometry.Segment import *


    def check(self):
        """assert that the line is correct (begin != end)

        Parameters
        ----------
        self : Segment
            A Segment object

        Returns
        -------
        None

        Raises
        ------
        PointSegmentError
            The beginning point and the ending point of an Segment
            can't be the same

        """
        if self.begin == self.end or (abs(self.begin) == 0 and abs(self.end) == 0):
            raise PointSegmentError(
                "The beginning point and the ending point of " "a Segment can't be the same"
            )
    from numpy import sqrt, array
    from numpy import arccos, array, dot, pi, cross
    from numpy.linalg import det, norm


    def distance_numpy(A, B, P):
        # from: https://gist.github.com/nim65s/5e9902cd67f094ce65b0
        """segment line AB, point P, where each one is an array([x, y])"""
        if all(A == P) or all(B == P):
            return 0
        if arccos(dot((P - A) / norm(P - A), (B - A) / norm(B - A))) > pi / 2:
            return norm(P - A)
        if arccos(dot((P - B) / norm(P - B), (A - B) / norm(A - B))) > pi / 2:
            return norm(P - B)
        # z component of the 2-D cross product (numpy 2 removed np.cross for 2-D vectors)
        u, v = A - B, A - P
        return abs(u[0] * v[1] - u[1] * v[0]) / norm(B - A)


    def comp_distance(self, Z):
        """Compute the distance of a point to the Segment

        Parameters
        ----------
        self : Segment
            A Segment object
        Z : complex
            Complex coordinate of the point

        Returns
        -------
        D : float
            distance of a point to the Segment
        """

        Z1 = array([self.begin.real, self.begin.imag, 0])
        Z2 = array([self.end.real, self.end.imag, 0])
        Z3 = array([Z.real, Z.imag, 0])
        return distance_numpy(Z1, Z2, Z3)
    # -*- coding: utf-8 -*-


    def comp_length(self):
        """Compute the length of the line

        Parameters
        ----------
        self : Segment
            A Segment object

        Returns
        -------
        length: float
            lenght of the line [m]

        Raises
        ------
        PointSegmentError
            Call Segment.check()

        """

        self.check()

        z1 = self.begin
        z2 = self.end

        return float(abs(z2 - z1))
    # -*- coding: utf-8 -*-
    from numpy import linspace

    from ....Methods.Machine import LINE_NPOINT_D
    from ....Methods.Geometry.Segment import NbPointSegmentDError


    def discretize(self, nb_point=LINE_NPOINT_D):
        """Return the discretize version of the Segment.
        Begin and end are always returned

        Parameters
        ----------
        self : Segment
            A Segment object
        nb_point : int
            Number of points to add to discretize the line (Default value = LINE_NPOINT_D)

        Returns
        -------
        list_point: list
            List of complex coordinate of the points

        Raises
        ------
        NbPointSegmentDError
            nb_point must be an integer >=
        """

        self.check()
        if not isinstance(nb_point, int):
            raise NbPointSegmentDError("discretize : nb_point must be an integer")
        if nb_point < 0:
            raise NbPointSegmentDError("nb_point must be >=0")

        # t start by 0 (begin) and end by 1 (end)
        # len(t) = nb_point +2 : begin + end + nb_point between
        t = linspace(0, 1, nb_point + 2)

        # We use the complex representation of the point
        z1 = self.begin
        z2 = self.end

        # Generate the points with the parametric representation of the line
        return z1 - (z1 - z2) * t
