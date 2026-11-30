    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates

        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z12|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))

        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(1j * -alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 + self.H1
        else:
            Z2 = Z1 - self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 - self.H1

        # symetry
        Z5 = Z4.conjugate()
        Z6 = Z3.conjugate()
        Z7 = Z2.conjugate()
        Z8 = Z1.conjugate()

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        point_dict["Z7"] = Z7
        point_dict["Z8"] = Z8

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        curve_list: list
            A list of 11 Segment

        """

        point_dict = self._comp_point_coordinate()

        # Creation of curve
        curve_list = list()
        if self.H0 > 0:
            curve_list.append(Segment(point_dict["Z1"], point_dict["Z2"]))
        curve_list.append(Segment(point_dict["Z2"], point_dict["Z3"]))
        if self.H1 > 0:
            curve_list.append(Segment(point_dict["Z3"], point_dict["Z4"]))
        curve_list.append(Segment(point_dict["Z4"], point_dict["Z5"]))
        if self.H1 > 0:
            curve_list.append(Segment(point_dict["Z5"], point_dict["Z6"]))
        curve_list.append(Segment(point_dict["Z6"], point_dict["Z7"]))
        if self.H0 > 0:
            curve_list.append(Segment(point_dict["Z7"], point_dict["Z8"]))

        return curve_list
