    from ....Methods.Geometry.PolarArc import *


    def check(self):
        """check if the PolarArc object is correct

        Parameters
        ----------
        self : PolarArc
            a PolarArc Object

        Returns
        -------
        None

        Raises
        ------
        AnglePolarArcError
            The angle of a polar arc must be different to 0

        """
        if self.angle == 0:
            raise AnglePolarArcError("The angle of a polar arc must be different to 0")
    # -*-- coding: utf-8 -*
    def comp_length(self):
        """Returns the length of the PolarArc

        Parameters
        ----------
        self : PolarArc
            a PolarArc object


        Returns
        -------
        length : float
            length of the PolarArc [m]
        """
        # check if the PolarArc is correct
        self.check()

        lines = self.get_lines()
        length = 0
        for line in lines:
            length += line.comp_length()
        return length
    def comp_point_ref(self, is_set=False):
        """Compute the point ref of the Surface

        Parameters
        ----------
        self : PolarArc
            A PolarArc object
        is_set: bool
            True to update the point_ref property

        Returns
        -------
        point_ref : complex
            the reference point of the surface
        """

        point_ref = self.point_ref
        if is_set:
            self.point_ref = point_ref
        return point_ref
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_surface(self):
        """Compute the PolarArc surface

        Parameters
        ----------
        self : PolarArc
            A PolarArc object

        Returns
        -------
        surf: float
            The PolarArc surface [m**2]

        """

        Rint = abs(self.point_ref) - self.height / 2
        Rext = Rint + self.height

        return (pi * Rext**2 - pi * Rint**2) * (self.angle / (2 * pi))
