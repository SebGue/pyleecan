    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        if self.is_outwards():
            rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            rot_sign = -1  # Rotation direction for Arc1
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
        line_dict["2-3"] = Arc1(Z2, Z3, rot_sign * self.R1, self.is_outwards())
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc3(Z4, Z5, self.is_outwards())
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Arc1(Z6, Z7, rot_sign * self.R1, self.is_outwards())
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
    from numpy import arcsin, exp, pi, sqrt
    from ....Classes.Arc1 import Arc1


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))
        slot_pitch = 2 * pi / self.Zs

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z8 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z7 = Z8 + self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * exp(1j * slot_pitch / 2)
            Z8 = Z8 * exp(1j * slot_pitch / 2)
            # Z7 = x7 + 1j*y7
            # Z6 = x + 1j * W3/2
            # C2,Z6 _|_ Z6,Z5 => Re(C2) = Re(Z6)
            # ||Z6,zc2|| = R1 => Zc2 = x + 1j*(W3/2+R1)
            # ||Z7,zc2||² = R1² => (x7-x)²+ (y7-(W3/2+R1))² = R1²

            # x² - 2*x7 x + (x7²+(y7-(W3/2+R1))²-R1²) = 0
            # D = 4*x7² - 4*(x7²+(y7-(W3/2+R1))²-R1²) = -4((y7-(W3/2+R1))²-R1²)
            # x = x7 + sqrt(-4((y7-(W3/2+R1))²-R1²))/2
            Z6 = (
                Z7.real
                + sqrt(-4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)) / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 + self.H3
            rot_sign = 1
        else:  # inward slot
            Z7 = Z8 - self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * exp(1j * slot_pitch / 2)
            Z8 = Z8 * exp(1j * slot_pitch / 2)
            Z6 = (
                Z7.real
                - sqrt(-4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)) / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 - self.H3
            rot_sign = -1

        # Tooth ref to slot
        Z1, Z2, Z3, Z4 = (
            Z8 * exp(-1j * slot_pitch / 2),
            Z7 * exp(-1j * slot_pitch / 2),
            Z6 * exp(-1j * slot_pitch / 2),
            Z5 * exp(-1j * slot_pitch / 2),
        )

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        # symetry
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        # Center
        A = Arc1(Z2, Z3, rot_sign * self.R1, self.is_outwards())
        point_dict["Zc1"] = A.get_center()
        point_dict["Zc2"] = (point_dict["Z4"] + point_dict["Z5"]) / 2
        point_dict["Zc3"] = point_dict["Zc1"].conjugate()
        return point_dict
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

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

    from numpy import arcsin, pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW28 import *


    def check(self):
        """Check that the SlotW28 object is correct

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        None

        Raises
        -------
        S28_RboW0CheckError
            You must have W0/2 < Rbo
        S28_R1W3CheckError
            W3 is too high comparing to the lamination bore radius (Rbo)
        S28_ZsCheckError
            There are too many slots to match W3 and R1
        """

        Rbo = self.get_Rbo()

        #    if self.R1 * 2 <= self.W0:
        #        raise S28_WCheckError("You must have W0 < 2*R1")

        if self.W0 * 0.5 / Rbo >= 1:
            raise S28_RboW0CheckError("You must have W0/2 < Rbo")

        if self.is_outwards():
            R1 = Rbo + self.H0 + self.R1
        else:
            R1 = Rbo - self.H0

        if self.W3 * 0.5 / R1 >= 1:
            raise S28_R1W3CheckError(
                "W3 is too high comparing to the lamination bore radius (Rbo)"
            )

        if self.R1 / R1 >= 1:
            raise S28_R1R1CheckError(
                "R1 is too high comparing to the lamination bore radius (Rbo)"
            )

        alpha = 2 * arcsin((2 * self.R1 + self.W3) * 0.5 / R1)

        if alpha > 2 * pi / self.Zs:
            raise S28_ZsCheckError("There are too many slots to match W3 and R1")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]
        if self.is_outwards():
            Ztan2 = Z5 + Z5.imag * (1 - 1j)
            return Ztan2.real - Rbo
        else:
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
            return Rbo - Ztan2.real
    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z2 = point_dict["Z2"]
        Z5 = point_dict["Z5"]
        Z7 = point_dict["Z7"]
        if self.is_outwards():
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
        else:
            Ztan2 = Z5 + Z5.imag * (+1 - 1j)
        Ztan1 = (Z2 + Z7) / 2.0

        return abs(Ztan2 - Ztan1)
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
