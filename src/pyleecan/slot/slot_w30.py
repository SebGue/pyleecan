    # -*- coding: utf-8 -*-

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        if self.R1 != 0:
            Z3 = point_dict["Z3"]
            Z4 = point_dict["Z4"]
            Z9 = point_dict["Z9"]
            Z10 = point_dict["Z10"]

        else:
            Z40 = point_dict["Z40"]
            Z100 = point_dict["Z100"]

        if self.R2 != 0:
            Z5 = point_dict["Z5"]
            Z6 = point_dict["Z6"]
            Z7 = point_dict["Z7"]
            Z8 = point_dict["Z8"]

        else:
            Z60 = point_dict["Z60"]
            Z80 = point_dict["Z80"]

        Z11 = point_dict["Z11"]
        Z12 = point_dict["Z12"]

        # Creation of curve
        line_dict = dict()

        # Closing Arc (Rbo)
        line_dict["12-1"] = Arc1(Z12, Z1, -self.get_Rbo(), is_trigo_direction=False)

        # Closing Active part
        line_dict["2-11"] = Segment(Z2, Z11)
        line_dict["11-2"] = Segment(Z11, Z2)

        if self.H0 > 0:
            line_dict["1-2"] = Segment(Z1, Z2)
            line_dict["11-12"] = Segment(Z11, Z12)
        else:
            line_dict["1-2"] = None
            line_dict["11-12"] = None

        if self.is_outwards():
            if self.R1 != 0 and self.R2 != 0:
                line_dict["2-3"] = Segment(Z2, Z3)
                line_dict["3-4"] = Arc1(Z3, Z4, self.R1)
                line_dict["4-5"] = Segment(Z4, Z5)
                line_dict["5-6"] = Arc1(Z5, Z6, self.R2)
                line_dict["6-7"] = Segment(Z6, Z7)
                line_dict["7-8"] = Arc1(Z7, Z8, self.R2)
                line_dict["8-9"] = Segment(Z8, Z9)
                line_dict["9-10"] = Arc1(Z9, Z10, self.R1)
                line_dict["10-11"] = Segment(Z10, Z11)

            elif self.R1 == 0 and self.R2 != 0:
                line_dict["2-40"] = Segment(Z2, Z40)
                line_dict["40-5"] = Segment(Z40, Z5)
                line_dict["5-6"] = Arc1(Z5, Z6, self.R2)
                line_dict["6-7"] = Segment(Z6, Z7)
                line_dict["7-8"] = Arc1(Z7, Z8, self.R2)
                line_dict["8-100"] = Segment(Z8, Z100)
                line_dict["100-11"] = Segment(Z100, Z11)

            elif self.R1 != 0 and self.R2 == 0:
                line_dict["2-3"] = Segment(Z2, Z3)
                line_dict["3-4"] = Arc1(Z3, Z4, self.R1)
                line_dict["4-60"] = Segment(Z4, Z60)
                line_dict["60-80"] = Segment(Z60, Z80)
                line_dict["80-9"] = Segment(Z80, Z9)
                line_dict["9-10"] = Arc1(Z9, Z10, self.R1)
                line_dict["10-11"] = Segment(Z10, Z11)

            elif self.R1 == 0 and self.R2 == 0:
                line_dict["2-40"] = Segment(Z2, Z40)
                line_dict["40-60"] = Segment(Z40, Z60)
                line_dict["60-80"] = Segment(Z60, Z80)
                line_dict["80-100"] = Segment(Z80, Z100)
                line_dict["100-11"] = Segment(Z100, Z11)

        else:
            if self.R1 != 0 and self.R2 != 0:
                line_dict["2-3"] = Segment(Z2, Z3)
                line_dict["3-4"] = Arc1(Z3, Z4, -self.R1, False)
                line_dict["4-5"] = Segment(Z4, Z5)
                line_dict["5-6"] = Arc1(Z5, Z6, -self.R2, False)
                line_dict["6-7"] = Segment(Z6, Z7)
                line_dict["7-8"] = Arc1(Z7, Z8, -self.R2, False)
                line_dict["8-9"] = Segment(Z8, Z9)
                line_dict["9-10"] = Arc1(Z9, Z10, -self.R1, False)
                line_dict["10-11"] = Segment(Z10, Z11)

            elif self.R1 == 0 and self.R2 != 0:
                line_dict["2-40"] = Segment(Z2, Z40)
                line_dict["40-5"] = Segment(Z40, Z5)
                line_dict["5-6"] = Arc1(Z5, Z6, -self.R2, False)
                line_dict["6-7"] = Segment(Z6, Z7)
                line_dict["7-8"] = Arc1(Z7, Z8, -self.R2, False)
                line_dict["8-100"] = Segment(Z8, Z100)
                line_dict["100-11"] = Segment(Z100, Z11)

            elif self.R1 != 0 and self.R2 == 0:
                line_dict["2-3"] = Segment(Z2, Z3)
                line_dict["3-4"] = Arc1(Z3, Z4, -self.R1, False)
                line_dict["4-60"] = Segment(Z4, Z60)
                line_dict["60-80"] = Segment(Z60, Z80)
                line_dict["80-9"] = Segment(Z80, Z9)
                line_dict["9-10"] = Arc1(Z9, Z10, -self.R1, False)
                line_dict["10-11"] = Segment(Z10, Z11)

            elif self.R1 == 0 and self.R2 == 0:
                line_dict["2-40"] = Segment(Z2, Z40)
                line_dict["40-60"] = Segment(Z40, Z60)
                line_dict["60-80"] = Segment(Z60, Z80)
                line_dict["80-100"] = Segment(Z80, Z100)
                line_dict["100-11"] = Segment(Z100, Z11)

        return line_dict
    from numpy import arcsin, exp, pi
    from ....Functions.Geometry.inter_line_line import inter_line_line
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z12|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))
        hsp = pi / self.Zs  # Half slot pitch

        Z0 = Rbo * exp(1j * 0)
        Z12 = Z0 * exp(1j * alpha)

        if self.is_outwards():
            Z11 = Z12 + self.H0

            Zp1 = Rbo * exp(1j * hsp)
            Zp2 = 2 * Rbo * exp(1j * hsp)
            Zp1 = Zp1 * exp(-1j * hsp) - (self.W3 / 2) * 1j
            Zp2 = Zp2 * exp(-1j * hsp) - (self.W3 / 2) * 1j

            Zp1 = Zp1 * exp(1j * hsp)
            Zp2 = Zp2 * exp(1j * hsp)

            Zp3 = Z12.real + self.H0 + self.H1
            Zp4 = Z12.real + self.H0 + self.H1 + 1j

            if self.R2 == 0:
                Zc1 = inter_line_line(Zp1, Zp2, Zp3, Zp4)
                Z80 = Zc1[0]

            else:
                ZR1 = Rbo * exp(1j * hsp)
                ZR2 = 2 * Rbo * exp(1j * hsp)
                ZR1 = ZR1 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R2 * 1j
                ZR2 = ZR2 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R2 * 1j

                ZR1 = ZR1 * exp(1j * hsp)
                ZR2 = ZR2 * exp(1j * hsp)

                ZR3 = Z12.real + self.H0 + self.H1 - self.R2
                ZR4 = Z12.real + self.H0 + self.H1 - self.R2 + 1j

                ZcenterR2 = inter_line_line(ZR2, ZR1, ZR3, ZR4)

                Z8 = inter_line_circle(Zp1, Zp2, self.R2, ZcenterR2[0])
                Z7 = inter_line_circle(Zp3, Zp4 + 1j, self.R2, ZcenterR2[0])

                # we can have approximation, but we want a line tangent. So we can approximate coordinate center of cercle at 10e-6
                if len(Z8) == 0:
                    Z8 = inter_line_circle(Zp1, Zp2, self.R2, ZcenterR2[0] + 1e-6 * 1j)

                if len(Z7) == 0:
                    Z7 = inter_line_circle(Zp3, Zp4 + 1j, self.R2, ZcenterR2[0] + 1e-6)

                Z8 = Z8[0]
                Z7 = Z7[0]
                Zc3 = ZcenterR2[0]

            Zp5 = Z11
            Zp6 = Z11 + 1j

            if self.R1 == 0:
                Zc2 = inter_line_line(Zp5, Zp6, Zp1, Zp2)
                Z100 = Zc2[0]

            else:
                Zt1 = Rbo * exp(1j * hsp)
                Zt2 = 2 * Rbo * exp(1j * hsp)
                Zt1 = Zt1 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R1 * 1j
                Zt2 = Zt2 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R1 * 1j

                Zt1 = Zt1 * exp(1j * hsp)
                Zt2 = Zt2 * exp(1j * hsp)

                Zt3 = Z12.real + self.H0 + self.R1
                Zt4 = Z12.real + self.H0 + self.R1 + 1j

                ZcenterR1 = inter_line_line(Zt2, Zt1, Zt3, Zt4)

                Z9 = inter_line_circle(Zp1, Zp2, self.R1, ZcenterR1[0])
                Z10 = inter_line_circle(Zp5, Zp6, self.R1, ZcenterR1[0])

                # we can have approximation, but we want a line tangent. So we can approximate coordinate center of cercle at 10e-6
                if len(Z9) == 0:
                    Z9 = inter_line_circle(Zp1, Zp2, self.R1, ZcenterR1[0] + 1e-6 * 1j)

                if len(Z10) == 0:
                    Z10 = inter_line_circle(Zp5, Zp6, self.R1, ZcenterR1[0] - 1e-6)

                Z9 = Z9[0]
                Z10 = Z10[0]
                Zc4 = ZcenterR1[0]

        # is internal
        else:
            Z11 = Z12 - self.H0

            Zp1 = Rbo * exp(1j * hsp)
            Zp2 = 2 * Rbo * exp(1j * hsp)
            Zp1 = Zp1 * exp(-1j * hsp) - (self.W3 / 2) * 1j
            Zp2 = Zp2 * exp(-1j * hsp) - (self.W3 / 2) * 1j

            Zp1 = Zp1 * exp(1j * hsp)
            Zp2 = Zp2 * exp(1j * hsp)

            Zp3 = Z12.real - self.H0 - self.H1
            Zp4 = Z12.real - self.H0 - self.H1 + 1j

            if self.R2 == 0:
                Zc1 = inter_line_line(Zp1, Zp2, Zp3, Zp4)
                Z80 = Zc1[0]

            else:
                ZR1 = Rbo * exp(1j * hsp)
                ZR2 = 2 * Rbo * exp(1j * hsp)
                ZR1 = ZR1 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R2 * 1j
                ZR2 = ZR2 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R2 * 1j

                ZR1 = ZR1 * exp(1j * hsp)
                ZR2 = ZR2 * exp(1j * hsp)

                ZR3 = Z12.real - self.H0 - self.H1 + self.R2
                ZR4 = Z12.real - self.H0 - self.H1 + self.R2 + 1j

                ZcenterR2 = inter_line_line(ZR2, ZR1, ZR3, ZR4)

                Z8 = inter_line_circle(Zp1, Zp2, self.R2, ZcenterR2[0])
                Z7 = inter_line_circle(Zp3, Zp4 + 1j, self.R2, ZcenterR2[0])

                # we can have approximation, but we want a line tangent. So we can approximate coordinate center of cercle at 10e-6
                if len(Z8) == 0:
                    Z8 = inter_line_circle(Zp1, Zp2, self.R2, ZcenterR2[0] + 1e-6 * 1j)

                if len(Z7) == 0:
                    Z7 = inter_line_circle(Zp3, Zp4 + 1j, self.R2, ZcenterR2[0] - 1e-6)

                Z8 = Z8[0]
                Z7 = Z7[0]
                Zc3 = ZcenterR2[0]

            Zp5 = Z11
            Zp6 = Z11 + 1j

            if self.R1 == 0:
                Zc2 = inter_line_line(Zp5, Zp6, Zp1, Zp2)
                Z100 = Zc2[0]

            else:
                Zt1 = Rbo * exp(1j * hsp)
                Zt2 = 2 * Rbo * exp(1j * hsp)
                Zt1 = Zt1 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R1 * 1j
                Zt2 = Zt2 * exp(-1j * hsp) - (self.W3 / 2) * 1j - self.R1 * 1j

                Zt1 = Zt1 * exp(1j * hsp)
                Zt2 = Zt2 * exp(1j * hsp)

                Zt3 = Z12.real - self.H0 - self.R1
                Zt4 = Z12.real - self.H0 - self.R1 + 1j

                ZcenterR1 = inter_line_line(Zt2, Zt1, Zt3, Zt4)

                Z9 = inter_line_circle(Zp1, Zp2, self.R1, ZcenterR1[0])
                Z10 = inter_line_circle(Zp5, Zp6, self.R1, ZcenterR1[0])

                # we can have approximation, but we want a line tangent. So we can approximate coordinate center of cercle at 10e-6
                if len(Z9) == 0:
                    Z9 = inter_line_circle(Zp1, Zp2, self.R1, ZcenterR1[0] + 1e-6 * 1j)

                if len(Z10) == 0:
                    Z10 = inter_line_circle(Zp5, Zp6, self.R1, ZcenterR1[0] + 1e-6)

                Z9 = Z9[0]
                Z10 = Z10[0]
                Zc4 = ZcenterR1[0]

        point_dict = dict()
        # symetry
        point_dict["Z12"] = Z12
        point_dict["Z11"] = Z11
        point_dict["Z2"] = Z11.conjugate()
        point_dict["Z1"] = Z12.conjugate()

        if self.R1 != 0:
            point_dict["Z10"] = Z10
            point_dict["Z9"] = Z9
            point_dict["Z4"] = Z9.conjugate()
            point_dict["Z3"] = Z10.conjugate()
            point_dict["Zc4"] = Zc4
            point_dict["Zc1"] = Zc4.conjugate()

        else:
            point_dict["Z100"] = Z100
            point_dict["Z40"] = Z100.conjugate()

        if self.R2 != 0:
            point_dict["Z8"] = Z8
            point_dict["Z7"] = Z7
            point_dict["Z6"] = Z7.conjugate()
            point_dict["Z5"] = Z8.conjugate()
            point_dict["Zc3"] = Zc3
            point_dict["Zc2"] = Zc3.conjugate()

        else:
            point_dict["Z80"] = Z80
            point_dict["Z60"] = Z80.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW30
            A SlotW15 object

        Returns
        -------
        curve_list: list
            A list of Segment and Arc

        """

        line_dict = self._comp_line_dict()

        if self.R1 != 0 and self.R2 != 0:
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
                line_dict["10-11"],
                line_dict["11-12"],
            ]

        elif self.R1 == 0 and self.R2 != 0:
            curve_list = [
                line_dict["1-2"],
                line_dict["2-40"],
                line_dict["40-5"],
                line_dict["5-6"],
                line_dict["6-7"],
                line_dict["7-8"],
                line_dict["8-100"],
                line_dict["100-11"],
                line_dict["11-12"],
            ]

        elif self.R1 != 0 and self.R2 == 0:
            curve_list = [
                line_dict["1-2"],
                line_dict["2-3"],
                line_dict["3-4"],
                line_dict["4-60"],
                line_dict["60-80"],
                line_dict["80-9"],
                line_dict["9-10"],
                line_dict["10-11"],
                line_dict["11-12"],
            ]

        elif self.R1 == 0 and self.R2 == 0:
            curve_list = [
                line_dict["1-2"],
                line_dict["2-40"],
                line_dict["40-60"],
                line_dict["60-80"],
                line_dict["80-100"],
                line_dict["100-11"],
                line_dict["11-12"],
            ]

        return [line for line in curve_list if line is not None]
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.SlotW30 import S30_W0Error
    from ....Methods.Slot.SlotW30 import S30_W3Error
    from ....Methods.Slot.SlotW30 import S30_R1Error
    from ....Methods.Slot.SlotW30 import S30_R2Error


    def check(self):
        """Check that the SlotW30 object is correct

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        None

        Raises
        -------
        S30_W0Error
            wrong definition of W0
        S30_W3Error
            wrong definition of W3
        S30_R1Error
            wrong definition of R1
        S30_R2Error
            wrong definition of R2
        """
        Rbo = self.get_Rbo()

        if self.W0 == 0:
            raise S30_W0Error("You must have W0 > 0")

        if self.W0 * 0.5 / Rbo >= 1:
            raise S30_W0Error("You must have W0/2 < Rbo")

        if self.is_outwards():
            R1 = Rbo + self.H0 + self.R1
        else:
            R1 = Rbo - self.H0 - self.R1

        if self.W3 * 0.5 / R1 >= 1:
            raise S30_W3Error(
                "W3 is too high comparing to the lamination bore radius (Rbo)"
            )

        if self.H1 < self.R1 + self.R2:
            raise S30_R1Error("You must have R1 + R2 < H1")

        R1 = self.R1
        R2 = self.R2

        self.R1 = 0
        self.R2 = 0
        point_dict = self._comp_point_coordinate()
        self.R1 = R1
        self.R2 = R2

        Z60 = point_dict["Z60"]
        Z80 = point_dict["Z80"]
        Z40 = point_dict["Z40"]
        Z100 = point_dict["Z100"]

        lr2 = abs(Z80 - Z60)
        lr1 = abs(Z100 - Z40) - self.W0

        if R2 >= lr2 / 2:
            raise S30_R2Error("R2 is too high")

        if R1 >= lr1 / 2:
            if self.R1 != 0:
                raise S30_R1Error("R1 is too high")
            else:
                raise S30_W3Error("W3 is too high")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        point_dict = self._comp_point_coordinate()
        if self.R2 != 0:
            Z7 = point_dict["Z7"]
            Z6 = point_dict["Z6"]
        else:
            Z7 = point_dict["Z60"]
            Z6 = point_dict["Z80"]

        Rbo = self.get_Rbo()

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Harc = float(Rbo * (1 - cos(alpha / 2)))

        if self.is_outwards():
            return abs(Z7) - Rbo

        else:
            return abs((Z7 + Z6) / 2 - Rbo)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """
        return self.H1
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        # comp_surface_active is an numerical computation (defined in Slot class)
        # comp_surface_opening is an analytical computation
        return self.comp_surface_active() + self.comp_surface_opening()
