    # -*- coding: utf-8 -*-

    from numpy import pi, cos, sin, tan, arcsin, exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM57
            A HoleM57 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """
        Rext = self.get_Rext()

        Rmax = Rext - self.H1
        Rmin = abs(self._comp_point_coordinate()["Z5"])

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM57
            A HoleM57 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        # all magnet has the same surface
        label = "magnet_" + str(index)
        if index in [0, 1] and getattr(self, label) is not None:
            return self.H2 * self.W4
        return 0
