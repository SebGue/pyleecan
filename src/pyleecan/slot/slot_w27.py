    # -*- coding: utf-8 -*-

    from numpy import arcsin, exp

    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW27
            A SlotW27 object

        Returns
        -------
        curve_list: list
            A list of 9 Segment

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
            line_dict["8-9"],
            line_dict["9-10"],
        ]
        return [line for line in curve_list if line is not None]
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW27 import *


    def check(self):
        """Check that the SlotW27 object is correct

        Parameters
        ----------
        self : SlotW27
            A SlotW27 object

        Returns
        -------
        None

        Raises
        -------
        S27_W01CheckError
            You must have W0 <= W1
        S27_W12CheckError
            You must have W1 <= W2
        S27_W03CheckError
            You must have W0 <= W3

        """
        if self.W1 < self.W0:
            raise S27_W01CheckError("You must have W0 <= W1")

        if self.W2 < self.W1:
            raise S27_W12CheckError("You must have W1 <= W2")

        if self.W3 < self.W0:
            raise S27_W03CheckError("You must have W0 <= W3")
