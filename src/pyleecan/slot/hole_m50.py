    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM50
            A HoleM50 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        # all magnet has the same surface
        label = "magnet_" + str(index)
        if index in [0, 1, 2] and getattr(self, label) is not None:
            return self.H3 * self.W4
        return 0
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_W5(self):
        """Compute the W5 width of the slot (cf schematics)

        Parameters
        ----------
        self : HoleM50
            a HoleM50 object

        Returns
        -------
        W5: float
            Cf schematics [m]

        """

        alpha = self.comp_alpha()

        # Distance fromZ8 to Z9
        L89 = (self.W0 / 2 - self.W1 / 2) / cos(alpha)

        return L89 - self.W4 - self.W2
