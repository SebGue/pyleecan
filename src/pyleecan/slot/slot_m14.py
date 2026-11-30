    from numpy import arcsin, exp, angle
    from ....Functions.Geometry.comp_flower_arc import comp_flower_arc


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        Z1 = Rbo * exp(-1j * self.W0 / 2)
        Z4 = Rbo * exp(+1j * self.W0 / 2)

        if self.is_outwards():
            Z2 = (Rbo + self.H0) * exp(-1j * self.W0 / 2)
            Z3 = (Rbo + self.H0) * exp(+1j * self.W0 / 2)
            ZM1 = (Rbo + self.H0) * exp(-1j * self.W1 / 2)
            ZM4 = (Rbo + self.H0) * exp(+1j * self.W1 / 2)
            (alpha_lim, ZM3, ZM2) = comp_flower_arc(
                abs(angle(ZM1) - angle(ZM4)), self.Rtopm, abs(ZM1) - self.H1
            )
            ZM0 = Rbo + self.H0 - self.H1
            Zc = ZM0 + self.Rtopm
        else:
            Z2 = (Rbo - self.H0) * exp(-1j * self.W0 / 2)
            Z3 = (Rbo - self.H0) * exp(+1j * self.W0 / 2)
            ZM1 = (Rbo - self.H0) * exp(-1j * self.W1 / 2)
            ZM4 = (Rbo - self.H0) * exp(+1j * self.W1 / 2)
            (alpha_lim, ZM3, ZM2) = comp_flower_arc(
                abs(angle(ZM1) - angle(ZM4)), self.Rtopm, abs(ZM1) + self.H1
            )
            ZM0 = Rbo - self.H0 + self.H1
            Zc = ZM0 - self.Rtopm

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM0"] = ZM0
        point_dict["Zc"] = Zc
        # symetry
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["ZM3"] = ZM3
        point_dict["ZM4"] = ZM4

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
        self : SlotM14
            A SlotM14 object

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

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM11 object is correct

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object

        Returns
        -------
        None
        """
        if self.W0 < self.W1:
            raise SlotCheckError("You must have W1 <= W0")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object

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
        self : SlotM14
            A SlotM14 object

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
        self : SlotM14
            A SlotM14 object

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
        self : SlotM14
            A SlotM14 object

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
    from numpy import pi, sin, arcsin, angle


    def comp_surface_active(self):
        """Compute the Slot inner active surface (by analytical computation)

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object

        Returns
        -------
        Swind: float
            Slot inner active surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]

        R1 = abs(ZM1)
        R2 = abs(ZM2)

        S1 = pi * R1**2 * (self.W1 / (2 * pi))
        S2 = pi * R2**2 * (self.W1 / (2 * pi))

        # Arc (Zm1,0,Zm2)
        alpha = -2 * angle(ZM2)
        Sarc1 = (R2**2.0) / 2.0 * (alpha - sin(alpha))

        # Arc (ZM1, Zc, ZM2)
        alpha = 2 * float(arcsin(-ZM2.imag / self.Rtopm))
        Sarc2 = (self.Rtopm**2.0) / 2.0 * (alpha - sin(alpha))

        return abs(S1 - S2) - Sarc1 + Sarc2
