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
