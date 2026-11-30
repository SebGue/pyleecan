    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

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

        if self.is_outwards():
            rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            rot_sign = -1  # Rotation direction for Arc1

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        if self.H1 > 0:
            line_dict["2-3"] = Arc1(
                Z2, Z3, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
            line_dict["3-4"] = Segment(Z3, Z4)
            line_dict["4-5"] = Arc3(Z4, Z5, self.is_outwards())
            line_dict["5-6"] = Segment(Z5, Z6)
            line_dict["6-7"] = Arc1(
                Z6, Z7, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
        elif self.H1 == 0:
            line_dict["2-3"] = Arc1(
                Z2, Z3, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
            line_dict["3-4"] = None
            line_dict["4-5"] = Arc3(Z3, Z6, self.is_outwards())
            line_dict["5-6"] = None
            line_dict["6-7"] = Arc1(
                Z6, Z7, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
        else:  # Should never be called
            raise Slot26_H1(Slot26_H1, "H1 can't be <0")

        if self.H0 > 0:
            line_dict["7-8"] = Segment(Z7, Z8)
        else:
            line_dict["7-8"] = None

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["2-7"] = Segment(Z2, Z7)
        line_dict["7-2"] = Segment(Z7, Z2)

        return line_dict


    class Slot26_H1(Exception):
        """ """

        pass
    from numpy import arcsin, exp, sqrt


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))
        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Zc1 = Z2.real + sqrt(self.R1**2 - (self.W0 / 2.0) ** 2)
            Z3 = Zc1 - self.R1 * 1j
            Zc2 = Zc1 + self.H1
            Z4 = Zc2 - 1j * self.R2
            Zbot = Zc2 + self.R2
        else:  # inward slot
            Z2 = Z1 - self.H0
            Zc1 = Z2.real - sqrt(self.R1**2 - (self.W0 / 2.0) ** 2)
            Z3 = Zc1 - self.R1 * 1j
            Zc2 = Zc1 - self.H1
            Z4 = Zc2 - 1j * self.R2
            Zbot = Zc2 - self.R2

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
        point_dict["Zc1"] = Zc1
        point_dict["Zc2"] = Zc2
        point_dict["Zbot"] = Zbot
        return point_dict
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Segment) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        curve_list: list
            A list of 4 Segment and 3 Arc1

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

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW26 import *


    def check(self):
        """Check that the SlotW26 object is correct

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        None

        Raises
        -------
        S26_WCheckError
            You must have W0 < 2*R1
        """
        if self.R1 * 2 <= self.W0:
            raise S26_WCheckError("You must have W0 < 2*R1")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        # Computation of the arc height (P1,0,P8)
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        # Height of the arc (P2,C1,P7)
        Hwind = self.comp_height_active()

        if self.is_outwards():
            return self.H0 + Hwind - Harc
        else:
            return self.H0 + Hwind + Harc
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        # Height of the arc (P2,C1,P7)
        alpha2 = arcsin(self.W0 / (2.0 * self.R1))
        Harc2 = float(self.R1 * (1 - cos(alpha2)))

        return self.H1 + self.R2 + self.R1 - Harc2
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
