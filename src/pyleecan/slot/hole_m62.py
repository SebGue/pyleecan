    # -*- coding: utf-8 -*-

    from numpy import abs

    from pyleecan.Classes.Arc1 import Arc1


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """

        Rbo = self.get_Rbo()

        Rmax = Rbo - self.H1

        if not self.W0_is_rad:
            point_dict = self._comp_point_coordinate()
            Rmin = abs(point_dict["Z1"])
        else:
            Rmin = Rbo - self.H1 - self.H0

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-

    from numpy import exp, pi, tan, arctan, sin, sqrt, arcsin


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """
        Rbo = self.get_Rbo()
        if self.W0_is_rad:  # Polar Arc
            return (
                self.W0 * (Rbo - self.H1) ** 2 / 2
                - self.W0 * (Rbo - self.H1 - self.H0) ** 2 / 2
            )

        else:  # Parallel side
            Rbo = self.get_Rbo()
            # Top surface
            alpha = 2 * arcsin((self.W0 / 2) / (Rbo - self.H1))
            Stop = ((Rbo - self.H1) ** 2) * (alpha - sin(alpha)) / 2

            # Bottom surface
            point_dict = self._comp_point_coordinate()
            Z1 = point_dict["Z1"]
            R1 = abs(Z1)
            alpha = 2 * arcsin((self.W0 / 2) / R1)
            Sbot = R1**2 * (alpha - sin(alpha)) / 2

            return self.H0 * self.W0 + Stop - Sbot
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index != 0:
            raise Exception("Only one magnet for HoleM62")
        if self.magnet_0 is not None:
            return self.comp_surface()  # Full magnet, no air
        return 0
    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        has_magnet : bool
            True if the magnets are not None
        """

        return self.magnet_0 is not None
