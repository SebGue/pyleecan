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
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object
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
            return self.H2 * self.W3
        return 0
    # -*- coding: utf-8 -*-

    from numpy import exp, sin

    from ....Functions.Geometry.inter_line_circle import inter_line_circle
    from ....Methods.Slot.HoleM53 import Slot53InterError


    def comp_W5(self):
        """Compute the W5 width of the hole (cf schematics)

        Parameters
        ----------
        self : HoleM53
            a HoleM53 object

        Returns
        -------
        W5: float
            Cf schematics [m]
        Raises
        --------
        Slot53InterError
            ERROR: Slot 53, Can't find Z11 coordinates

        """

        Rext = self.get_Rext()

        Z7 = Rext - self.H0 - 1j * self.W1 / 2
        Z8 = Z7 + (self.H2 - self.H3) * sin(self.W4)
        Z10 = (self.W2 + self.W3) * exp(-1j * self.W4) + Z8

        # Z1 and Z11 are defined as intersection between line and circle
        Zlist = inter_line_circle(Z8, Z10, Rext - self.H1)
        if len(Zlist) == 2 and Zlist[0].imag < 0 and Zlist[0].real > 0:
            Z11 = Zlist[0]
        elif len(Zlist) == 2 and Zlist[1].imag < 0 and Zlist[1].real > 0:
            Z11 = Zlist[1]
        else:
            raise Slot53InterError("ERROR: Slot 53, Can't find Z11 coordinates")

        return abs(Z11 - Z8) - self.W2 - self.W3
