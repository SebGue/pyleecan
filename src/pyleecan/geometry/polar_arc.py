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
