    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None
        line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc1(Z4, Z5, abs(Z5))
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        if self.H0 > 0:
            line_dict["7-8"] = Segment(Z7, Z8)
        else:
            line_dict["7-8"] = None

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["3-6"] = Segment(Z3, Z6)
        line_dict["6-3"] = Segment(Z6, Z3)
        line_dict["7-2"] = Segment(Z7, Z2)

        return line_dict
    from numpy import arcsin, exp, sqrt


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """

        if self.is_cstt_tooth:
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = (Rbo + self.H0) * exp(-1j * alpha)
            Z3 = Z2.real + self.get_H1() - 1j * self.W1 / 2

            H2 = sqrt(self.H2**2 - ((self.W2 - self.W1) / 2.0) ** 2)
            Z4 = Z3.real + H2 - 1j * self.W2 / 2
        else:  # inward slot
            Z2 = (Rbo - self.H0) * exp(-1j * alpha)
            Z3 = Z2.real - self.get_H1() - 1j * self.W1 / 2

            H2 = sqrt(self.H2**2 - ((self.W2 - self.W1) / 2.0) ** 2)
            Z4 = Z3.real - H2 - 1j * self.W2 / 2

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs, arcsin, exp, pi, sin


    def _comp_W(self):
        """Compute W1 and W2 method (cste tooth compatibility)

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object
        Zs : int
            Number of Slot

        Returns
        -------
        None

        """
        Rbo = self.get_Rbo()

        # To compute the slot width we use the fact that
        # alpha_tooth + alpha_slot = slot_pitch
        slot_pitch = 2 * pi / self.Zs

        # H0 and H1 are radial
        if self.is_outwards():
            R1 = Rbo + self.get_H1() + self.H0
        else:
            R1 = Rbo - self.get_H1() - self.H0

        alpha_T1 = float(arcsin(self.W3 / (2 * R1)))
        alpha_S1 = slot_pitch - 2 * alpha_T1
        self.W1 = 2 * sin(alpha_S1 / 2) * R1

        # H2 is parallel to the tooth axis
        if self.is_outwards():
            R2 = np_abs(R1 * exp(1j * alpha_T1) + self.H2)
        else:
            R2 = np_abs(R1 * exp(1j * alpha_T1) - self.H2)

        alpha_T2 = float(arcsin(self.W3 / (2 * R2)))
        alpha_S2 = slot_pitch - 2 * alpha_T2
        self.W2 = 2 * sin(alpha_S2 / 2) * R2
    # -*- coding: utf-8 -*-

    from pyleecan.Classes._check import check_var, raise_


    def _set_W3(self, value):
        """setter of W3"""
        check_var("W3", value, "float", Vmin=0)
        self._W3 = value

        # Compute W1 and W2 to match W3 tooth constraint
        try:
            self._comp_W()
        except Exception:
            pass
    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        curve_list: list
            A list of 6 Segment and 1 Arc

        """

        line_dict = self._comp_line_dict()

        curve_list = [
            line_dict["1-2"],
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
        ]
        return [line for line in curve_list if line is not None]
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW23 import *


    def check(self):
        """Check that the SlotW23 object is correct

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        None

        Raises
        -------
        S23_W01CheckError
            You must have W0 <= W1
        S23_H1rCheckError
            With H1 in radian, you must have H1 < pi/2

        """

        if self.H1_is_rad and self.H1 >= pi / 2:
            raise S23_H1rCheckError("With H1 in radian, you must have H1 < pi/2")

        if self.W1 is not None and self.W1 < self.W0:
            raise S23_W01CheckError("You must have W0 <= W1")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]

        if self.is_outwards():
            return abs(Z4) - Rbo
        else:
            return Rbo - abs(Z4)
