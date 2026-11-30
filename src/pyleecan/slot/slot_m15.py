    from numpy import arcsin, exp, cos


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        Z1 = Rbo * exp(-1j * self.W0 / 2)

        # alpha_lim = 2 * arcsin(self.W1 * 0.5 / self.Rtopm)  # Angle of the top arc
        # H_top_arc = self.Rtopm * (1 - cos(alpha_lim / 2))  # Height of the top arc
        if self.is_outwards():
            Z2 = (Rbo + self.H0) * exp(-1j * self.W0 / 2)
        else:  # inward slot
            Z2 = (Rbo - self.H0) * exp(-1j * self.W0 / 2)

        alpha_M = float(arcsin(self.W1 / (2 * abs(Z2))))
        ZM1 = abs(Z2) * exp(-1j * alpha_M)
        if self.is_outwards():
            ZM0 = abs(Z2) - self.H1
            Zc = ZM0 + self.Rtopm
        else:  # inward slot
            ZM0 = abs(Z2) + self.H1
            Zc = ZM0 - self.Rtopm

        sign = -1 if self.is_outwards() else 1
        x = abs(Z2) - sign * (
            -self.H1 + self.Rtopm - (self.Rtopm**2 - self.W1**2 / 4) ** 0.5
        )
        ZM2 = x - 1j * self.W1 / 2

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM0"] = ZM0
        point_dict["Zc"] = Zc
        # symetry
        point_dict["Z3"] = Z2.conjugate()
        point_dict["Z4"] = Z1.conjugate()
        point_dict["ZM3"] = ZM2.conjugate()
        point_dict["ZM4"] = ZM1.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        curve_list: list
            A list of 3 Segments

        """
        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        # Creation of curve
        curve_list = list()
        if self.H0 > 0:
            curve_list.append(Segment(Z1, Z2))
        if self.is_outwards():
            curve_list.append(Arc1(Z2, Z3, Rbo + self.H0, is_trigo_direction=True))
        else:
            curve_list.append(Arc1(Z2, Z3, Rbo - self.H0, is_trigo_direction=True))
        if self.H0 > 0:
            curve_list.append(Segment(Z3, Z4))

        return curve_list
    # -*- coding: utf-8 -*-

    from numpy import sin, cos

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM13 object is correct

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        None
        """
        Rbo = self.get_Rbo()

        # conversion W0 rad -> m
        W0_m = 2 * (Rbo - self.H0) * sin(self.W0 / 2)

        if W0_m < self.W1:
            raise SlotCheckError("You must have W1 <= W0")
        if 2 * self.Rtopm < self.W1:
            raise SlotCheckError("You must have W1 <= 2*Rtopm")
    # -*- coding: utf-8 -*-


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return self.W0
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        return self.H1
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        R1 = abs(Z1)
        R2 = abs(Z2)

        S1 = pi * R1**2 * (self.W0 / (2 * pi))
        S2 = pi * R2**2 * (self.W0 / (2 * pi))

        return abs(S1 - S2)
    # -*- coding: utf-8 -*-
    from numpy import arcsin, sin


    def comp_surface_active(self):
        """Compute the Slot active inner surface (by analytical computation)

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """

        # "Main rectangle"
        point_dict = self._comp_point_coordinate()
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]
        S1 = abs(ZM1 - ZM2) * self.W1

        # Top Arc
        alpha = 2 * float(arcsin(self.W1 / (2 * self.Rtopm)))
        Sarc = (self.Rtopm**2.0) / 2.0 * (alpha - sin(alpha))

        # Bottom polar to remove
        alpha = 2 * float(arcsin(self.W1 / (2 * abs(ZM1))))
        Sarc2 = (abs(ZM1) ** 2.0) / 2.0 * (alpha - sin(alpha))

        return S1 + Sarc - Sarc2
