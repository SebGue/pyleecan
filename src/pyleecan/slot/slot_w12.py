    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        if self.is_outwards():
            rot_sign = True
        else:  # inward slot
            rot_sign = False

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
        line_dict["1-2"] = Segment(Z1, Z2)

        if self.R1 > 0:  # R1=0 => Z2==Z3
            line_dict["2-3"] = Arc3(Z2, Z3, rot_sign)
        else:
            line_dict["2-3"] = None

        if self.H1 > 0:  # H1=0 => Z3==Z4
            line_dict["3-4"] = Segment(Z3, Z4)
        else:
            line_dict["3-4"] = None

        line_dict["4-5"] = Arc3(Z4, Z5, rot_sign)

        if self.H1 > 0:  # H1=0 => Z5==Z6
            line_dict["5-6"] = Segment(Z5, Z6)
        else:
            line_dict["5-6"] = None

        if self.R1 > 0:  # R1=0 => Z6==Z7
            line_dict["6-7"] = Arc3(Z6, Z7, rot_sign)
        else:
            line_dict["6-7"] = None

        line_dict["7-8"] = Segment(Z7, Z8)

        # Closing Arc
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["3-6"] = Segment(Z3, Z6)
        line_dict["6-3"] = Segment(Z6, Z3)

        return line_dict
    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = 2*R2
        alpha = float(arcsin(self.R2 / Rbo))

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2 + self.R1 * 2
            Z4 = Z3 + self.H1
            Zc1 = Z2 + self.R1
            Zi2 = Z4.real + self.R2
        else:  # inward slot
            Z2 = Z1 - self.H0
            Z3 = Z2 - self.R1 * 2
            Z4 = Z3 - self.H1
            Zc1 = Z2 - self.R1
            Zi2 = Z4.real - self.R2
        Zc2 = Z4.real

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Zc1"] = Zc1
        point_dict["Zc2"] = Zc2
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        point_dict["Zc3"] = Zc1.conjugate()
        point_dict["Zi1"] = Zc1 - 1j * self.R1
        point_dict["Zi2"] = Zi2
        point_dict["Zi3"] = point_dict["Zc3"] + 1j * self.R1

        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import arcsin, exp

    from ....Classes.Arc3 import Arc3
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve
        in the list

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        curve_list: list
            A list of 4 Segment and 3 Arc3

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
    from ....Methods.Slot.SlotW12 import *


    def check(self):
        """Check that the SlotW12 object is correct

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        None

        Raises
        -------
        S12_R20CheckError
            You must have R2 > 0
        S12_RboCheckError
            You must have R2 < Rbo
        """

        Rbo = self.get_Rbo()

        if self.R2 <= 0:
            raise S12_R20CheckError("You must have R2 > 0")

        if self.R2 / Rbo >= 1:
            raise S12_RboCheckError("You must have R2 < Rbo")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.R2 / Rbo))
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        # Computation of the arc height
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        if self.is_outwards():
            return self.H0 - Harc + self.R1 * 2 + self.H1 + self.R2
        else:
            return self.H0 + Harc + self.R1 * 2 + self.H1 + self.R2
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H1 + self.R2
    # -*- coding: utf-8 -*-

    from numpy import pi, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW12
            A SlotW12 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
