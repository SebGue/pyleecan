    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates

        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z12|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))

        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(1j * -alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 + self.H1
        else:
            Z2 = Z1 - self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 - self.H1

        # symetry
        Z5 = Z4.conjugate()
        Z6 = Z3.conjugate()
        Z7 = Z2.conjugate()
        Z8 = Z1.conjugate()

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        point_dict["Z7"] = Z7
        point_dict["Z8"] = Z8

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        curve_list: list
            A list of 11 Segment

        """

        point_dict = self._comp_point_coordinate()

        # Creation of curve
        curve_list = list()
        if self.H0 > 0:
            curve_list.append(Segment(point_dict["Z1"], point_dict["Z2"]))
        curve_list.append(Segment(point_dict["Z2"], point_dict["Z3"]))
        if self.H1 > 0:
            curve_list.append(Segment(point_dict["Z3"], point_dict["Z4"]))
        curve_list.append(Segment(point_dict["Z4"], point_dict["Z5"]))
        if self.H1 > 0:
            curve_list.append(Segment(point_dict["Z5"], point_dict["Z6"]))
        curve_list.append(Segment(point_dict["Z6"], point_dict["Z7"]))
        if self.H0 > 0:
            curve_list.append(Segment(point_dict["Z7"], point_dict["Z8"]))

        return curve_list
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotM16 import *


    def check(self):
        """Check that the SlotM16 object is correct

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        None

        Raises
        -------
        S29_W01CheckError
            You must have W0 < W1

        """
        if self.W1 <= self.W0:
            raise S16_W01CheckError("You must have W0 < W1")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]

        Rbo = self.get_Rbo()

        if self.is_outwards():
            return abs(Z4) - Rbo
        else:
            return Rbo - abs((Z4 + Z5) / 2)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]

        if self.is_outwards():
            R1 = abs((Z3 + Z6) / 2)
            R2 = abs(Z4)
        else:
            R1 = abs((Z4 + Z5) / 2)
            R2 = abs(Z3)
        return R2 - R1
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        Rbo = self.get_Rbo()

        S0 = self.H0 * self.W0
        S1 = self.H1 * self.W1

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        # Because Slamination = S - Zs * Sslot
        if self.is_outwards():
            return S0 + S1 - Sarc
        else:
            return S0 + S1 + Sarc
    # -*- coding: utf-8 -*-


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        return self.W1 * self.H1
