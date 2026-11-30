    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.Arc3 import Arc3


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        if self.is_outwards():
            rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            rot_sign = -1  # Rotation direction for Arc1
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        # Creation of curve
        line_dict = dict()
        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
        else:
            line_dict["1-2"] = None
        line_dict["2-3"] = Arc1(Z2, Z3, rot_sign * self.R1, self.is_outwards())
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc3(Z4, Z5, self.is_outwards())
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Arc1(Z6, Z7, rot_sign * self.R1, self.is_outwards())
        if self.H0 > 0:
            line_dict["7-8"] = Segment(Z7, Z8)
        else:
            line_dict["7-8"] = None

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(Z8, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["2-7"] = Segment(Z2, Z7)
        line_dict["7-2"] = Segment(Z7, Z2)

        return line_dict
    from numpy import arcsin, exp, pi, sqrt
    from ....Classes.Arc1 import Arc1


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))
        slot_pitch = 2 * pi / self.Zs

        # comp point coordinate (in complex)
        Z0 = Rbo * exp(1j * 0)
        Z8 = Z0 * exp(-1j * alpha)

        if self.is_outwards():
            Z7 = Z8 + self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * exp(1j * slot_pitch / 2)
            Z8 = Z8 * exp(1j * slot_pitch / 2)
            # Z7 = x7 + 1j*y7
            # Z6 = x + 1j * W3/2
            # C2,Z6 _|_ Z6,Z5 => Re(C2) = Re(Z6)
            # ||Z6,zc2|| = R1 => Zc2 = x + 1j*(W3/2+R1)
            # ||Z7,zc2||² = R1² => (x7-x)²+ (y7-(W3/2+R1))² = R1²

            # x² - 2*x7 x + (x7²+(y7-(W3/2+R1))²-R1²) = 0
            # D = 4*x7² - 4*(x7²+(y7-(W3/2+R1))²-R1²) = -4((y7-(W3/2+R1))²-R1²)
            # x = x7 + sqrt(-4((y7-(W3/2+R1))²-R1²))/2
            Z6 = (
                Z7.real
                + sqrt(-4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)) / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 + self.H3
            rot_sign = 1
        else:  # inward slot
            Z7 = Z8 - self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * exp(1j * slot_pitch / 2)
            Z8 = Z8 * exp(1j * slot_pitch / 2)
            Z6 = (
                Z7.real
                - sqrt(-4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)) / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 - self.H3
            rot_sign = -1

        # Tooth ref to slot
        Z1, Z2, Z3, Z4 = (
            Z8 * exp(-1j * slot_pitch / 2),
            Z7 * exp(-1j * slot_pitch / 2),
            Z6 * exp(-1j * slot_pitch / 2),
            Z5 * exp(-1j * slot_pitch / 2),
        )

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        # symetry
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        # Center
        A = Arc1(Z2, Z3, rot_sign * self.R1, self.is_outwards())
        point_dict["Zc1"] = A.get_center()
        point_dict["Zc2"] = (point_dict["Z4"] + point_dict["Z5"]) / 2
        point_dict["Zc3"] = point_dict["Zc1"].conjugate()
        return point_dict
