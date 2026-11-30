    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM53
            a HoleM53 object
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
        S0 = Segment(point_dict["Z4"], point_dict["Z3"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["Z3s"], point_dict["Z4s"])
        mag_dict["magnet_1"] = S1.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import cos, exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        Rmax = Rext - self.H1
        Z7 = Rext - self.H0 - 1j * self.W1 / 2
        Z6 = Z7 - 1j * (self.H2 - self.H3) * cos(self.W4)
        Z4 = (self.W2 - 1j * self.H3) * exp(-1j * self.W4) + Z6

        Rmin = min(abs(Z7), abs(Z4))
        return (Rmin, Rmax)
