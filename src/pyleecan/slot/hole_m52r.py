    # -*- coding: utf-8 -*-

    from numpy import exp, pi, tan


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM52R
            A HoleM52R object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """

        Smag = self.comp_surface_magnets()
        # one side rectangular air area
        Srect = self.W1 * (self.H1 - self.H2) - (4 - pi) * self.R0**2 / 4

        return Smag + 2 * Srect
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM52R
            A HoleM52R object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """
        return self.W0 * self.H1 if index == 0 and self.magnet_0 else 0
