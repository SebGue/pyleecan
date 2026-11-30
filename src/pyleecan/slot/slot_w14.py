    # -*- coding: utf-8 -*-

    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Segment) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        curve_list: list
            A list of 8 Segment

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
        ]
        return [line for line in curve_list if line is not None]
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW14 import *


    def check(self):
        """Check that the SlotW14 object is correct

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        None

        Raises
        -------
        S14_Rbo0CheckError
            You must have W0/2 < Rbo
        S14_Rbo1CheckError
            W3 is too high comparing to the lamination bore radius (Rbo)
        """

        Rbo = self.get_Rbo()
        H1 = self.get_H1()

        if self.W0 * 0.5 / Rbo >= 1:
            raise S14_Rbo0CheckError("You must have W0/2 < Rbo")

        if self.is_outwards():
            R1 = Rbo + self.H0 + H1
        else:
            R1 = Rbo - self.H0 - H1

        if self.W3 * 0.5 / R1 >= 1:
            raise S14_Rbo1CheckError(
                "W3 is too high comparing to the lamination bore radius (Rbo)"
            )
