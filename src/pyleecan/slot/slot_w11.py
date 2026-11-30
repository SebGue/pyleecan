    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve
        in the list

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

        Returns
        -------
        curve_list: list
            A list of 7 Segment and 2 Arc1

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

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW11 import *


    def check(self):
        """Check that the SlotW11 object is correct

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

        Returns
        -------
        None

        Raises
        -------
        S11_W01CheckError
            You must have W0 <= W1
        S11_RWCheckError
            You must have 2*R1 <= W2
        S11_RHCheckError
            You must have R1 <= H2
        S11_H1rCheckError
            With H1 in radian, you must have H1 < pi/2"""

        if self.W0 is None:
            return "You must set W0 !"
        if self.W1 is None and not self.is_cstt_tooth:
            return "You must set W1 !"
        if self.W2 is None and not self.is_cstt_tooth:
            return "You must set W2 !"
        elif self.H0 is None:
            return "You must set H0 !"
        elif self.H1 is None:
            return "You must set H1 !"
        elif self.H2 is None:
            return "You must set H2 !"
        elif self.R1 is None:
            return "You must set R1 !"
        elif self.is_cstt_tooth and self.W3 is None:
            return "In constant tooth mode, you must set W3 !"

        if self.R1 <= 0:
            raise S11_R1CheckError("You must have R1 > 0")

        if self.H1_is_rad and self.H1 >= pi / 2:
            raise S11_H1rCheckError("With H1 in radian, you must have H1 < pi/2")
            # return "With H1 in radian, you must have H1 < pi/2"

        if self.W1 is None or self.W0 is None:
            pass
        else:
            if self.W1 < self.W0:
                raise S11_W01CheckError("You must have W0 <= W1")

        if not self.W1 is None or not self.W2 is None:
            if 2 * self.R1 > self.W2 and (not self.W2 is None or not self.R1 is None):
                raise S11_RWCheckError("You must have 2*R1 <= W2")

        if self.R1 > self.H2:
            raise S11_RHCheckError("You must have R1 <= H2")

        if self.H1_is_rad and self.H1 >= pi / 2:
            raise S11_H1rCheckError("With H1 in radian, you must have H1 < pi/2")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import cos, exp, arcsin, array
    from ....Classes.Arc1 import Arc1


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        if self.is_outwards():
            if self.R1 * 2 == self.W2:
                # Computation of the arc height
                alpha = self.comp_angle_opening() / 2
                Harc = float(Rbo * (1 - cos(alpha)))
                return self.H0 + self.get_H1() + self.H2 - Harc

            else:
                line_dict = self._comp_line_dict()
                Arc = line_dict["6-7"]
                Ndisc = 200
                point_list = Arc.discretize(Ndisc)
                point_list = array(point_list)
                return max(abs(point_list)) - Rbo

        else:
            # Computation of the arc height
            alpha = self.comp_angle_opening() / 2
            Harc = float(Rbo * (1 - cos(alpha)))
            return self.H0 + self.get_H1() + self.H2 + Harc
