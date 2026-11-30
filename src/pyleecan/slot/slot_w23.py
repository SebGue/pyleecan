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
