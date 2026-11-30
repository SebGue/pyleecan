    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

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
        Z9 = point_dict["Z9"]

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Segment(Z4, Z5)
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)
        if self.H0 > 0:
            line_dict["8-9"] = Segment(Z8, Z9)
        else:
            line_dict["8-9"] = None

        # Closing Arc (Rbo)
        line_dict["9-1"] = Arc1(Z9, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["3-7"] = Segment(Z3, Z7)
        line_dict["7-3"] = Segment(Z7, Z3)
        line_dict["8-2"] = Segment(Z8, Z2)

        # closing wedge
        line_dict["8-2"] = Segment(Z8, Z2)
        line_dict["2-8"] = Segment(Z2, Z8)

        return line_dict
    from numpy import arcsin, cos, exp, pi, sin


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()
        hssp = pi / self.Zs

        # alpha is the angle to rotate P0 so ||P1,P9|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))
        Harc = float(Rbo * (1 - cos(alpha)))
        H1 = self.get_H1()

        Z1 = Rbo * exp(-1j * alpha)
        if self.is_outwards():
            R1 = Rbo - Harc + self.H0 + H1
            Z2 = Z1 + self.H0
        else:
            R1 = Rbo - Harc - self.H0 - H1
            Z2 = Z1 - self.H0
        # In the slot ref: Z3=x7+j*y7 with x7 = R1
        # In the tooth ref: Zt7 = xt7 + j*yt7 with yt7 = W3/2
        # Zt7 = Z3 * exp(1j*hsp) = (x7+jy7)*(cos(hsp)+1j*sin(hsp))
        # yt7 = W3/2 = x7*sin(hsp)+y7*cos(hsp)
        Z3 = R1 + 1j * (self.W3 / 2 - R1 * sin(hssp)) / cos(hssp)

        # Z3t is Z3 in tooth ref
        Z3t = Z3 * exp(1j * hssp)
        if self.is_outwards():
            Z4t = Z3t + self.H3
        else:
            Z4t = Z3t - self.H3
        # In the slot ref: Z5=x5+j*y5 with y5 = 0
        # In the tooth ref: Zt5 = xt5 + j*yt5 with xt5 = xt6
        # Zt5 = Z5 * exp(1j*hsp) = x5*cos(hsp)+1j*x5*sin(hsp)
        # x5 = real(Z4t)/cos(hsp)

        Z5 = Z4t.real / cos(hssp)
        Z4 = Z4t * exp(-1j * hssp)

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z4.conjugate()
        point_dict["Z7"] = Z3.conjugate()
        point_dict["Z8"] = Z2.conjugate()
        point_dict["Z9"] = Z1.conjugate()

        return point_dict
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
