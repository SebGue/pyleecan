    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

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

        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        Zw1s = point_dict["Zw1s"]
        Zw2s = point_dict["Zw2s"]

        # Creation of curve
        line_dict = dict()
        line_dict["1-2"] = Segment(Z1, Z2)
        line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Segment(Z4, Z5)
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)

        # Winding lines
        line_dict["w1-2"] = Segment(Zw1, Z2)
        line_dict["2-w1"] = Segment(Z2, Zw1)
        line_dict["4-w2"] = Segment(Z4, Zw2)
        line_dict["w2-w1"] = Segment(Zw2, Zw1)
        line_dict["w1-w2"] = Segment(Zw1, Zw2)

        line_dict["w2s-5"] = Segment(Zw2s, Z5)
        line_dict["7-w1s"] = Segment(Z7, Zw1s)
        line_dict["w1s-w2s"] = Segment(Zw1s, Zw2s)

        line_dict["w1s-7"] = Segment(Zw1s, Z7)

        line_dict["w2s-w1s"] = Segment(Zw2s, Zw1s)
        line_dict["w2-w2s"] = Segment(Zw2, Zw2s)

        line_dict["7-2"] = Segment(Z7, Z2)
        line_dict["2-7"] = Segment(Z2, Z7)

        line_dict["8-1"] = Arc1(Z8, Z1, -abs(Z8), is_trigo_direction=False)

        if self.H2 == 0:
            line_dict["7w-2w"] = Arc1(Z7, Z2, -abs(Z7), is_trigo_direction=False)

        return line_dict
    # -*- coding: utf-8 -*-
    from numpy import pi, exp, arcsin, sin
    from ....Functions.Geometry.inter_line_line import inter_line_line


    def _comp_point_coordinate(self):
        """Compute the point coordinate needed to plot the Slot.

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates

        """

        Rbo = self.get_Rbo()
        hsp = pi / self.Zs  # Half slot pitch

        alpha = arcsin(self.W1 / (2 * Rbo))

        # Point used to define geometry of slot
        Z1 = Rbo * exp(1j * alpha)
        Z2 = Z1 - self.H2
        Z3 = Z2 - ((self.W1 - self.W0) / 2) * sin(self.H1) - 1j * ((self.W1 - self.W0) / 2)
        Z4 = Z3 - self.H0

        # Set points in correct base with a rotation
        Z1 = Z1 * exp(-1j * hsp)
        Z2 = Z2 * exp(-1j * hsp)
        Z3 = Z3 * exp(-1j * hsp)
        Z4 = Z4 * exp(-1j * hsp)

        Z5 = Z4.conjugate()
        Z6 = Z3.conjugate()
        Z7 = Z2.conjugate()
        Z8 = Z1.conjugate()

        Zmid = (Z2 + Z7) / 2

        # Zw are points used to define geometry of winding
        Zw1 = Zmid - 1j * self.W2 / 2
        Zc = Zw1 - 1
        Zw2 = inter_line_line(Z5, Z4, Zw1, Zc)
        Zw2 = Zw2[0]

        Zw1s = Zw1.conjugate()
        Zw2s = Zw2.conjugate()

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        point_dict["Z7"] = Z7
        point_dict["Z8"] = Z8

        point_dict["Zw1"] = Zw1
        point_dict["Zw2"] = Zw2
        point_dict["Zw1s"] = Zw1s
        point_dict["Zw2s"] = Zw2s

        return point_dict
