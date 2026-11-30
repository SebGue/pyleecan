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
