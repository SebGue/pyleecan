    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM51
            a HoleM51 object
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
        S0 = Segment(point_dict["Z18"], point_dict["Z19"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["Z13"], point_dict["Z14"])
        mag_dict["magnet_1"] = S1.comp_normal()
        S2 = Segment(point_dict["Z8"], point_dict["Z9"])
        mag_dict["magnet_2"] = S2.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi
            mag_dict["magnet_2"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        (Rmin, Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        Rmax = Rext - self.H1
        Rmin = Rext - self.H0 - self.H2

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index == 0 and self.magnet_0:
            return self.W7 * self.H2
        if index == 1 and self.magnet_1:
            return self.W3 * self.H2
        if index == 2 and self.magnet_2:
            return self.W5 * self.H2
        return 0
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_width(self):
        """Compute the width of the Hole (cf schematics)

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        Whole: float
            Width of the Hole (cf schematics) [m]

        """

        Rext = self.get_Rext()
        return 2 * sin(self.W1 / 2) * (Rext - self.H1)
