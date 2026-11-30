    # -*- coding: utf-8 -*-

    from numpy import abs


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """
        point_dict = self._comp_point_coordinate()
        Rbo = self.get_Rbo()

        if self.top_flat:
            Rmax = abs(point_dict["Z2"])
            Rmin = abs((point_dict["Z1"] + point_dict["Z4"]) / 2)

        else:
            Rmax = Rbo - self.H1
            Rmin = abs((point_dict["Z1"] + point_dict["Z4"]) / 2)
        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-

    from numpy import sqrt, arctan, sin, arcsin


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """
        if self.top_flat:
            return self.H0 * self.W0

        else:
            Rbo = self.get_Rbo()
            alpha = 2 * arcsin((self.W0 / 2) / (Rbo - self.H1))

            return self.H0 * self.W0 + (((Rbo - self.H1) ** 2) * (alpha - sin(alpha)) / 2)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index != 0:
            raise Exception("Only one magnet for HoleM63")
        if self.magnet_0 is not None:
            return self.comp_surface()  # Full magnet, no air
        return 0
    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : HoleM63
            A HoleM63 object

        Returns
        -------
        has_magnet : bool
            True if the magnets are not None
        """

        return self.magnet_0 is not None
