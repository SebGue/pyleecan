    from ....Methods.Geometry.Circle import *


    def check(self):
        """assert the Circle is correct (the radius > 0)

        Parameters
        ----------
        self : Circle
            A Circle object

        Returns
        -------
        None

        Raises
        ------
        RadiusCircleError
            The radius of a circle must be >=  0

        """
        if self.radius < 0:
            raise RadiusCircleError("The radius of a circle must be >= 0")
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_length(self):
        """Compute the length of the circle

        Parameters
        ----------
        self : Circle
            A Circle object

        Returns
        -------
        length : float
            the length of the circle [m]

        """
        # Check if the circle is correct
        self.check()

        length = self.radius * 2 * pi

        return length
