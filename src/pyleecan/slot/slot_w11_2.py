    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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
    from numpy import arcsin, exp, pi
    from ....Functions.Geometry.inter_line_line import inter_line_line
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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
            Zc1 = Z4 + 1j * self.R1
            Z4c = Z4

        else:  # inward slot
            Z2 = Z1 - self.H0
            Z3 = Z2.real - H1 + -1j * self.W1 / 2.0
            Z4 = Z3.real - (self.H2 - self.R1) - 1j * self.W2 / 2.0
            Z4c = Z4

            c = (Z4.imag - Z3.imag) / (Z4.real - Z3.real)
            b = Z4.imag - c * Z4.real

            # straight equation
            y = c * 0.5 + b
            Zl2 = y * 1j + 0.5

            Zct1 = Z1 - self.H2 - H1 - self.H0 + self.R1 - 1j
            Zct2 = Zct1 + 2j

            Zi = inter_line_line(Z3, Zl2, Zct1, Zct2)
            Zc1 = Zi[0] + self.R1 * 1j

            if abs(2 * self.R1 - self.W2) < 1e-6:
                Zc1 = Z4c + self.R1 * 1j
                Z5 = Zc1 - self.R1

            else:
                Z4 = inter_line_circle(Z3, Zl2, self.R1, Zc1)
                Z4 = Z4[0]

                Zct1 = Z1 - self.H2 - H1 - self.H0 - 1j
                Zct2 = Zct1 + 2j

                Z5 = inter_line_circle(Zct1, Zct2, self.R1, Zc1)

                if len(Z5) == 0:
                    Z5 = inter_line_circle(Zct1, Zct2, self.R1, Zc1 - 0.0000001)
                Z5 = Z5[0]

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z4c"] = Z4c
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z5.conjugate()
        point_dict["Z7"] = Z4.conjugate()
        point_dict["Z7c"] = Z4c.conjugate()
        point_dict["Z8"] = Z3.conjugate()
        point_dict["Z9"] = Z2.conjugate()
        point_dict["Z10"] = Z1.conjugate()

        point_dict["Zc1"] = Zc1
        point_dict["Zc2"] = Zc1.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import abs as arcsin, exp, pi, cos, tan


    def _comp_W(self):
        """Compute W1 and W2 method (cste tooth compatibility)

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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
                    - self.W3 / (2 * tan(slot_pitch / 2) * cos(slot_pitch / 2))
                )
            )
    # -*- coding: utf-8 -*-

    from ....Classes._check import check_var


    def _set_W3(self, value):
        """setter of W3

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object
        value : float
            value of W3
        """

        check_var("W3", value, "float", Vmin=0)
        self._W3 = value

        # Compute W1 and W2 to match W3 tooth constraint
        try:
            self._comp_W()
        except Exception:
            pass
    def build_geometry(self):
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve
        in the list

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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

    from ....Methods.Slot.SlotW11_2 import *


    def check(self):
        """Check that the SlotW11_2 object is correct

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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
            raise S11_2_R1CheckError("You must have R1 > 0")

        if self.H1_is_rad and self.H1 >= pi / 2:
            raise S11_2_H1rCheckError("With H1 in radian, you must have H1 < pi/2")
            # return "With H1 in radian, you must have H1 < pi/2"

        if self.W1 is None or self.W0 is None:
            pass
        else:
            if self.W1 < self.W0:
                raise S11_2_W01CheckError("You must have W0 <= W1")

        if not self.W1 is None or not self.W2 is None:
            if 2 * self.R1 >= self.W2 and (not self.W2 is None or not self.R1 is None):
                raise S11_2_RWCheckError("You must have 2*R1 <= W2")

        if self.R1 > self.H2:
            raise S11_2_RHCheckError("You must have R1 <= H2")

        if self.H1_is_rad and self.H1 >= pi / 2:
            raise S11_2_H1rCheckError("With H1 in radian, you must have H1 < pi/2")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import cos, array


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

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
