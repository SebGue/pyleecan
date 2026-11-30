    from numpy import exp, pi, cos, sin, tan, angle, sqrt
    from ....Functions.Geometry.inter_line_circle import inter_line_circle
    from ....Functions.Geometry.inter_line_line import inter_line_line


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM61
            A HoleM61 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        # comp point coordinate (in complex)

        Z1 = (Rbo - self.H0) + 1j * self.W0 / 2
        Z2 = Z1 + self.H1

        Zc61 = -1j * self.W3 / 2 * exp(1j * pi / self.Zh)
        Zc62 = (1 - 1j * self.W3 / 2) * exp(1j * pi / self.Zh)

        Zc63 = Z1 + 1j
        Z6 = inter_line_line(Z1, Zc63, Zc61, Zc62)
        Z6 = Z6[0]

        Zc31 = -1j * (self.W3 / 2 + self.H1) * exp(1j * pi / self.Zh)
        Zc32 = (1 - 1j * (self.W3 / 2 + self.H1)) * exp(1j * pi / self.Zh)

        Zc33 = Z2 + 1j
        Z3 = inter_line_line(Z2, Zc33, Zc31, Zc32)
        Z3 = Z3[0]

        # radius Rbo - H2
        Zint5 = inter_line_circle(Z6, Zc61, Rbo - self.H2)
        # Select the point with Re(Z) > 0 and Im(z) >0
        if Zint5[0].real > 0 and Zint5[0].imag > 0:
            Z5 = Zint5[0]
        else:
            Z5 = Zint5[1]

        # radius Rbo - H2
        Zint4 = inter_line_circle(Z3, Zc31, Rbo - self.H2)
        # Select the point with Re(Z) > 0 and Im(z) >0
        if Zint4[0].real > 0 and Zint4[0].imag > 0:
            Z4 = Zint4[0]
        else:
            Z4 = Zint4[1]

        # add possibility to create hole without magnet
        if self.W1 != None and self.W2 != None:
            # draw magnet
            Zm1 = Z1
            Zm2 = Z2
            Zm3 = Z2 + 1j * self.W1
            Zm4 = Z1 + 1j * self.W1

            Zcm1 = ((Z3 + Z4) / 2) * exp(-1j * pi / self.Zh)
            Zcm2 = Zcm1 + 1j * self.H1

            Zm5 = (Zcm1 - self.W2 / 2) * exp(1j * pi / self.Zh)
            Zm6 = (Zcm1 + self.W2 / 2) * exp(1j * pi / self.Zh)
            Zm7 = (Zcm2 + self.W2 / 2) * exp(1j * pi / self.Zh)
            Zm8 = (Zcm2 - self.W2 / 2) * exp(1j * pi / self.Zh)

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6

        # add possibility to create hole without magnet
        if self.W1 != None and self.W2 != None:
            point_dict["ZM1"] = Zm1
            point_dict["ZM2"] = Zm2
            point_dict["ZM3"] = Zm3
            point_dict["ZM4"] = Zm4
            point_dict["ZM5"] = Zm5
            point_dict["ZM6"] = Zm6
            point_dict["ZM7"] = Zm7
            point_dict["ZM8"] = Zm8

        # Draw the right hole by symmetry
        point_dict["Z7"] = Z1.conjugate()
        point_dict["Z8"] = Z2.conjugate()
        point_dict["Z9"] = Z3.conjugate()
        point_dict["Z10"] = Z4.conjugate()
        point_dict["Z11"] = Z5.conjugate()
        point_dict["Z12"] = Z6.conjugate()

        # add possibility to create hole without magnet
        if self.W1 != None and self.W2 != None:
            point_dict["ZM9"] = Zm1.conjugate()
            point_dict["ZM10"] = Zm2.conjugate()
            point_dict["ZM11"] = Zm3.conjugate()
            point_dict["ZM12"] = Zm4.conjugate()
            point_dict["ZM13"] = Zm5.conjugate()
            point_dict["ZM14"] = Zm6.conjugate()
            point_dict["ZM15"] = Zm7.conjugate()
            point_dict["ZM16"] = Zm8.conjugate()

        return point_dict
    from numpy import pi

    from pyleecan.Classes.Arc1 import Arc1
    from pyleecan.Classes.Segment import Segment
    from pyleecan.Classes.SurfLine import SurfLine
    from pyleecan.Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Segment) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : HoleM61
            A HoleM61 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
            True to avoid line superposition

        Returns
        -------
        surf_list: list
            List of SurfLine needed to draw the HoleM58

        """
        Rbo = self.get_Rbo()

        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        vent_label = lam_label + "_" + surf_type + "_R" + str(R_id) + "-"
        mag_label = lam_label + "_" + HOLEM_LAB + "_R" + str(R_id) + "-"

        # Get all the points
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

        # add possibility to create hole without magnet
        if self.W1 != None and self.W2 != None:
            ZM1 = point_dict["ZM1"]
            ZM2 = point_dict["ZM2"]
            ZM3 = point_dict["ZM3"]
            ZM4 = point_dict["ZM4"]
            ZM5 = point_dict["ZM5"]
            ZM6 = point_dict["ZM6"]
            ZM7 = point_dict["ZM7"]
            ZM8 = point_dict["ZM8"]
            ZM9 = point_dict["ZM9"]
            ZM10 = point_dict["ZM10"]
            ZM11 = point_dict["ZM11"]
            ZM12 = point_dict["ZM12"]
            ZM13 = point_dict["ZM13"]
            ZM14 = point_dict["ZM14"]
            ZM15 = point_dict["ZM15"]
            ZM16 = point_dict["ZM16"]

        surf_list = list()
        # Create all the surfaces for all the cases

        # surface Hole without magnet
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z4))
        curve_list.append(
            Arc1(
                begin=Z4,
                end=Z5,
                radius=Rbo - self.H2,
                is_trigo_direction=True,
            )
        )
        curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z1))
        point_ref = (Z3 + Z6) / 2
        S2 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # surface Hole without magnet
        curve_list = list()
        curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z9))
        curve_list.append(Segment(Z9, Z10))
        curve_list.append(
            Arc1(
                begin=Z10,
                end=Z11,
                radius=Rbo - self.H2,
                is_trigo_direction=True,
            )
        )
        curve_list.append(Segment(Z11, Z12))
        curve_list.append(Segment(Z12, Z7))

        point_ref = (Z9 + Z12) / 2
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # add possibility to create hole without magnet
        if self.W1 != None and self.W2 != None:
            # Magnet_2 surface
            curve_list = list()
            curve_list.append(Segment(ZM1, ZM2))
            curve_list.append(Segment(ZM2, ZM3))
            curve_list.append(Segment(ZM3, ZM4))
            curve_list.append(Segment(ZM4, ZM1))
            point_ref = (ZM1 + ZM3) / 2
            SM2 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface between magnet_2 and magnet_3
            curve_list = list()
            curve_list.append(Segment(ZM4, ZM3))
            curve_list.append(Segment(ZM3, Z3))
            curve_list.append(Segment(Z3, ZM5))
            curve_list.append(Segment(ZM5, ZM8))
            curve_list.append(Segment(ZM8, Z6))
            curve_list.append(Segment(Z6, ZM4))
            point_ref = (Z3 + ZM4) / 2
            S23 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Surface for magnet_3
            curve_list = list()
            curve_list.append(Segment(ZM5, ZM6))
            curve_list.append(Segment(ZM6, ZM7))
            curve_list.append(Segment(ZM7, ZM8))
            curve_list.append(Segment(ZM8, ZM5))

            point_ref = (ZM5 + ZM7) / 2
            SM3 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface between magnet_3 and top of slot
            curve_list = list()
            curve_list.append(Segment(ZM6, Z4))
            curve_list.append(
                Arc1(begin=Z4, end=Z5, radius=Rbo - self.H2, is_trigo_direction=True)
            )
            curve_list.append(Segment(Z5, ZM7))
            curve_list.append(Segment(ZM7, ZM6))

            point_ref = (Z5 + ZM6) / 2
            S3T = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface without magnet_2 but with magnet_3
            curve_list = list()
            curve_list.append(Segment(Z1, Z2))
            curve_list.append(Segment(Z2, Z3))
            curve_list.append(Segment(Z3, ZM5))
            curve_list.append(Segment(ZM5, ZM8))
            curve_list.append(Segment(ZM8, Z6))
            curve_list.append(Segment(Z6, Z1))
            point_ref = (Z1 + Z3) / 2
            SW02 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface without magnet_3 but with magnet_2
            curve_list = list()
            curve_list.append(Segment(ZM3, Z3))
            curve_list.append(Segment(Z3, Z4))
            curve_list.append(
                Arc1(begin=Z4, end=Z5, radius=Rbo - self.H2, is_trigo_direction=True)
            )
            curve_list.append(Segment(Z5, Z6))
            curve_list.append(Segment(Z6, ZM4))
            curve_list.append(Segment(ZM4, ZM3))

            point_ref = (Z5 + Z3) / 2
            SW03 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Magnet_1 surface
            curve_list = list()
            curve_list.append(Segment(ZM9, ZM10))
            curve_list.append(Segment(ZM10, ZM11))
            curve_list.append(Segment(ZM11, ZM12))
            curve_list.append(Segment(ZM12, ZM9))
            point_ref = (ZM10 + ZM12) / 2
            SM1 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface between magnet_1 and magnet_0
            curve_list = list()
            curve_list.append(Segment(ZM11, ZM12))
            curve_list.append(Segment(ZM12, Z12))
            curve_list.append(Segment(Z12, ZM16))
            curve_list.append(Segment(ZM16, ZM13))
            curve_list.append(Segment(ZM13, Z9))
            curve_list.append(Segment(Z9, ZM11))
            point_ref = (Z9 + ZM12) / 2
            S10 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Surface for magnet_0
            curve_list = list()
            curve_list.append(Segment(ZM13, ZM14))
            curve_list.append(Segment(ZM14, ZM15))
            curve_list.append(Segment(ZM15, ZM16))
            curve_list.append(Segment(ZM16, ZM13))

            point_ref = (ZM13 + ZM15) / 2
            SM0 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface between magnet_0 and top of slot
            curve_list = list()
            curve_list.append(Segment(ZM15, Z11))
            curve_list.append(
                Arc1(begin=Z11, end=Z10, radius=Rbo - self.H2, is_trigo_direction=True)
            )
            curve_list.append(Segment(Z10, ZM14))
            curve_list.append(Segment(ZM14, ZM15))

            point_ref = (Z10 + ZM15) / 2
            S0T = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface without magnet_1 but with magnet_0
            curve_list = list()
            curve_list.append(Segment(Z7, Z8))
            curve_list.append(Segment(Z8, Z9))
            curve_list.append(Segment(Z9, ZM13))
            curve_list.append(Segment(ZM13, ZM16))
            curve_list.append(Segment(ZM16, Z12))
            curve_list.append(Segment(Z12, Z7))
            point_ref = (Z12 + Z8) / 2
            SW01 = SurfLine(line_list=curve_list, point_ref=point_ref)

            # Air surface without magnet_0 but with magnet_1
            curve_list = list()
            curve_list.append(Segment(ZM11, Z9))
            curve_list.append(Segment(Z9, Z10))
            curve_list.append(
                Arc1(begin=Z10, end=Z11, radius=Rbo - self.H2, is_trigo_direction=True)
            )
            curve_list.append(Segment(Z11, Z12))
            curve_list.append(Segment(Z12, ZM12))
            curve_list.append(Segment(ZM12, ZM11))

            point_ref = (Z10 + Z12) / 2
            SW00 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones

        # add possibility to create hole without magnet
        surf_list = list()
        if self.W1 != None and self.W2 != None:
            if self.magnet_0:
                SM0.label = mag_label + "T0-S0"
                S0T.label = vent_label + "T0-S0"
                surf_list += [SM0, S0T]
                if self.magnet_1:
                    SM1.label = mag_label + "T1-S0"
                    S10.label = vent_label + "T1-S0"
                    surf_list += [
                        S10,
                        SM1,
                    ]
                    if self.magnet_2:
                        SM2.label = mag_label + "T2-S0"
                        surf_list += [SM2]
                        if self.magnet_3:
                            SM3.label = mag_label + "T3-S0"
                            S23.label = vent_label + "T2-S0"
                            S3T.label = vent_label + "T3-S0"
                            surf_list += [S23, SM3, S3T]
                        else:
                            SW03.label = vent_label + "T2-S0"
                            surf_list += [SW03]
                    else:
                        if self.magnet_3:
                            SW02.label = vent_label + "T2-S0"
                            SM3.label = mag_label + "T2-S0"
                            S3T.label = vent_label + "T3-S0"
                            surf_list += [SW02, SM3, S3T]
                        else:
                            S2.label = vent_label + "T2-S0"
                            surf_list += [S2]

                else:
                    SW01.label = vent_label + "T1-S0"
                    surf_list += [SW01]
                    if self.magnet_2:
                        SM2.label = mag_label + "T1-S0"
                        surf_list += [SM2]
                        if self.magnet_3:
                            SM3.label = mag_label + "T2-S0"
                            S23.label = vent_label + "T1-S0"
                            S3T.label = vent_label + "T3-S0"
                            surf_list += [S23, SM3, S3T]
                        else:
                            SW03.label = vent_label + "T2-S0"
                            surf_list += [SW03]
                    else:
                        if self.magnet_3:
                            SW02.label = vent_label + "T2-S0"
                            SM3.label = mag_label + "T1-S0"
                            S3T.label = vent_label + "T3-S0"
                            surf_list += [SW02, SM3, S3T]
                        else:
                            S2.label = vent_label + "T1-S0"
                            surf_list += [S2]
            else:
                if self.magnet_1:
                    SW00.label = vent_label + "T0-S0"
                    SM1.label = mag_label + "T0-S0"
                    surf_list += [SW00, SM1]
                    if self.magnet_2:
                        SM2.label = mag_label + "T1-S0"
                        surf_list += [SM2]
                        if self.magnet_3:
                            SM3.label = mag_label + "T2-S0"
                            S23.label = vent_label + "T1-S0"
                            S3T.label = vent_label + "T2-S0"
                            surf_list += [S23, SM3, S3T]
                        else:
                            SW03.label = vent_label + "T1-S0"
                            surf_list += [SW03]
                    else:
                        if self.magnet_3:
                            SW02.label = vent_label + "T1-S0"
                            SM3.label = mag_label + "T1-S0"
                            S3T.label = vent_label + "T2-S0"
                            surf_list += [SW02, SM3, S3T]
                        else:
                            S2.label = vent_label + "T1-S0"
                            surf_list += [S2]
                else:
                    S1.label = vent_label + "T0-S0"
                    surf_list += [S1]
                    if self.magnet_2:
                        SM2.label = mag_label + "T0-S0"
                        surf_list += [SM2]
                        if self.magnet_3:
                            SM3.label = mag_label + "T1-S0"
                            S23.label = vent_label + "T1-S0"
                            S3T.label = vent_label + "T2-S0"
                            surf_list += [S23, SM3, S3T]
                        else:
                            SW03.label = vent_label + "T1-S0"
                            surf_list += [SW03]
                    else:
                        if self.magnet_3:
                            SW02.label = vent_label + "T1-S0"
                            SM3.label = mag_label + "T1-S0"
                            S3T.label = vent_label + "T2-S0"
                            surf_list += [SW02, SM3, S3T]
                        else:
                            S2.label = vent_label + "T1-S0"
                            surf_list += [S2]

        else:
            S1.label = vent_label + "T0-S0"
            surf_list += [S1]
            S2.label = vent_label + "T1-S0"
            surf_list += [S2]

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM61 import *
    from numpy import sqrt


    def check(self):
        """Check that the HoleM61 object is correct

        Parameters
        ----------
        self : HoleM61
            A HoleM61 object

        Returns
        -------
        None

        Raises
        _______
        S61_WCheckError
            You must have H1 < H0
            You must have H2 < H0
        """
        # Check that everything is set
        if self.W0 is None:
            raise S61_NoneError("You must set W0 !")

        # add possibility to create hole without magnet
        # elif self.W1 is None:
        #    raise S61_NoneError("You must set W1 !")
        # elif self.W2 is None:
        #    raise S61_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S61_NoneError("You must set W3 !")
        elif self.H0 is None:
            raise S61_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S61_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S61_NoneError("You must set H2 !")

        if self.H1 > self.H0:
            raise S61_WCheckError("You must have H1 < H0")

        if self.H2 > self.H0:
            raise S61_WCheckError("You must have H2 < H0")
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM61
            a HoleM61 object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        # Comp magnet
        point_dict = self._comp_point_coordinate()

        mag_dict = dict()
        S0 = Segment(point_dict["ZM7"], point_dict["ZM8"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["ZM4"], point_dict["ZM1"])
        mag_dict["magnet_1"] = S1.comp_normal()
        S2 = Segment(point_dict["ZM9"], point_dict["ZM12"])
        mag_dict["magnet_2"] = S2.comp_normal()
        S3 = Segment(point_dict["ZM16"], point_dict["ZM15"])
        mag_dict["magnet_3"] = S3.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi
            mag_dict["magnet_2"] += pi
            mag_dict["magnet_3"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
