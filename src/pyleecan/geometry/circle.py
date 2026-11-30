    def comp_point_ref(self, is_set=False):
        """Compute the point ref of the Surface

        Parameters
        ----------
        self : Circle
            A Circle object
        is_set: bool
            True to update the point_ref property

        Returns
        -------
        point_ref : complex
            the reference point of the surface
        """

        point_ref = self.center
        if is_set:
            self.point_ref = point_ref
        return point_ref
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_surface(self):
        """Compute the circle surface

        Parameters
        ----------
        self : Circle
            A Circle object

        Returns
        -------
        surf: float
            The circle surface [m**2]

        """

        return pi * self.radius**2
