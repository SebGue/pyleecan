    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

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

        if self.is_outwards():
            rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            rot_sign = -1  # Rotation direction for Arc1

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None

        H1 = self.get_H1()
        if H1 == 0 and self.W1 == self.W0:
            line_dict["2-3"] = None
        else:
            line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)

        if self.R1 * 2 < self.W2:
            line_dict["4-5"] = Arc1(
                Z4, Z5, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
            line_dict["5-6"] = Segment(Z5, Z6)
            line_dict["6-7"] = Arc1(
                Z6, Z7, rot_sign * self.R1, is_trigo_direction=self.is_outwards()
            )
        else:
            line_dict["4-5"] = None
            line_dict["5-6"] = Arc3(Z4, Z7, self.is_outwards())
            line_dict["6-7"] = None

        line_dict["7-8"] = Segment(Z7, Z8)
        if H1 == 0 and self.W1 == self.W0:
            line_dict["8-9"] = None
        else:
            line_dict["8-9"] = Segment(Z8, Z9)

        if self.H0 > 0:
            line_dict["9-10"] = Segment(Z9, Z10)
        else:
            line_dict["9-10"] = None

        # Closing Arc
        line_dict["10-1"] = Arc1(Z10, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["3-8"] = Segment(Z3, Z8)
        line_dict["8-3"] = Segment(Z8, Z3)
        line_dict["9-2"] = Segment(Z9, Z2)

        return line_dict
    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        H1 = self.get_H1()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z2 = Z1 + self.H0
            Z3 = Z2.real + H1 + -1j * self.W1 / 2.0
            Z4 = Z3.real + (self.H2 - self.R1) - 1j * self.W2 / 2.0
            Z5 = Z4 + self.R1 + self.R1 * 1j
            # rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            Z2 = Z1 - self.H0
            Z3 = Z2.real - H1 + -1j * self.W1 / 2.0
            Z4 = Z3.real - (self.H2 - self.R1) - 1j * self.W2 / 2.0
            Z5 = Z4 - self.R1 + self.R1 * 1j
            # rot_sign = -1  # Rotation direction for Arc1

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z5.conjugate()
        point_dict["Z7"] = Z4.conjugate()
        point_dict["Z8"] = Z3.conjugate()
        point_dict["Z9"] = Z2.conjugate()
        point_dict["Z10"] = Z1.conjugate()
        point_dict["Zc1"] = Z4 + 1j * self.R1
        point_dict["Zc2"] = point_dict["Z7"] - 1j * self.R1

        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs, arcsin, exp, pi, sin, sqrt, cos, arccos, tan


    def _comp_W(self):
        """Compute W1 and W2 method (cste tooth compatibility)

        Parameters
        ----------
        self : SlotW11
            A SlotW11 object
        Zs : int
            Number of Slot

        Returns
        -------
        None

        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z10|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z1 = Z0 * exp(-1j * alpha)

        Harc = Rbo - abs(Z1.real)

        # To compute the slot width we use the fact that
        # alpha_tooth + alpha_slot = slot_pitch
        slot_pitch = 2 * pi / self.Zs

        # H0 and H1 are radial
        if self.is_outwards():
            radius = Rbo + self.get_H1() + self.H0
        else:
            radius = Rbo - self.get_H1() - self.H0

        alpha_T1 = float(arcsin(self.W3 / (2 * radius)))
        alpha_S1 = slot_pitch - 2 * alpha_T1
        self.W1 = 2 * tan(alpha_S1 / 2) * radius

        # define W2
        if self.is_outwards():
            self.W2 = (
                2
                * tan(slot_pitch / 2)
                * (
                    Rbo
                    - Harc
                    + self.H0
                    + self.get_H1()
                    + self.H2
                    - self.R1
                    - self.W3 / (2 * tan(slot_pitch / 2) * cos(slot_pitch / 2))
                )
            )

        else:
            self.W2 = (
                2
                * tan(slot_pitch / 2)
                * (
                    Rbo
                    - Harc
                    - self.H0
                    - self.get_H1()
                    - self.H2
                    + self.R1
                    + self.W3 / (2 * tan(slot_pitch / 2) * cos(slot_pitch / 2))
                )
            )
    # -*- coding: utf-8 -*-

    from pyleecan.Classes._check import check_var, raise_


    def _set_W3(self, value):
        """setter of W3"""
        check_var("W3", value, "float", Vmin=0)
        self._W3 = value

        # Compute W1 and W2 to match W3 tooth constraint
        try:
            self._comp_W()
        except Exception:
            pass
