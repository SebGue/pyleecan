    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM50
            a HoleM50 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        # Comp magnet
        point_dict = self._comp_point_coordinate()

        mag_dict = dict()
        S0 = Segment(point_dict["Z5"], point_dict["Z4"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["Z4s"], point_dict["Z5s"])
        mag_dict["magnet_1"] = S1.comp_normal()

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import angle, arcsin, arctan, array, cos, exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : HoleM50
            A HoleM50 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]
        """

        Rmax = self.get_Rext() - self.H1

        point_dict = self._comp_point_coordinate()
        Rmin = min(abs(point_dict["Z5"]), abs(point_dict["Z7"]))

        return (Rmin, Rmax)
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
