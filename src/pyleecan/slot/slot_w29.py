    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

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
        Z10 = point_dict["Z10"]
        Z11 = point_dict["Z11"]
        Z12 = point_dict["Z12"]

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        if self.W0 != self.W1:
            line_dict["2-3"] = Segment(Z2, Z3)
        else:
            line_dict["2-3"] = None

        if self.H1 > 0:
            line_dict["3-4"] = Segment(Z3, Z4)
        else:
            line_dict["3-4"] = None
        if self.W1 != self.W2:
            line_dict["4-5"] = Segment(Z4, Z5)
        else:
            line_dict["4-5"] = None
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)
        if self.W1 != self.W2:
            line_dict["8-9"] = Segment(Z8, Z9)
        else:
            line_dict["8-9"] = None
        if self.H1 > 0:
            line_dict["9-10"] = Segment(Z9, Z10)
        else:
            line_dict["9-10"] = None

        if self.W0 != self.W1:
            line_dict["10-11"] = Segment(Z10, Z11)
        else:
            line_dict["10-11"] = None

        if self.H0 > 0:
            line_dict["11-12"] = Segment(Z11, Z12)
        else:
            line_dict["11-12"] = None

        # Closing Arc (Rbo)
        line_dict["12-1"] = Arc1(Z12, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["4-9"] = Segment(Z4, Z9)
        line_dict["9-4"] = Segment(Z9, Z4)

        line_dict["11-2"] = Segment(Z11, Z2)
        line_dict["2-11"] = Segment(Z2, Z11)

        return line_dict
    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z12|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))

        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 + self.H1
            Z5 = Z4 - (self.W2 - self.W1) * 1j / 2.0
            Z6 = Z5 + self.H2
        else:
            Z2 = Z1 - self.H0
            Z3 = Z2 - (self.W1 - self.W0) * 1j / 2.0
            Z4 = Z3 - self.H1
            Z5 = Z4 - (self.W2 - self.W1) * 1j / 2.0
            Z6 = Z5 - self.H2

        point_dict = dict()

        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        # symetry
        point_dict["Z7"] = Z6.conjugate()
        point_dict["Z8"] = Z5.conjugate()
        point_dict["Z9"] = Z4.conjugate()
        point_dict["Z10"] = Z3.conjugate()
        point_dict["Z11"] = Z2.conjugate()
        point_dict["Z12"] = Z1.conjugate()
        return point_dict
