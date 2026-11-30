    from numpy import exp, pi, cos, sin, tan
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rext = self.get_Rext()

        # comp point coordinate (in complex)
        alpha = self.comp_alpha()

        Wslot = 2 * sin(self.W1 / 2) * (Rext - self.H1)
        L = 0.5 * (Wslot - self.W0) / cos(alpha)  # ||P2,P5||

        # Center of the hole
        Z0 = Rext - self.H0
        Z2 = Z0 + 1j * self.W0 / 2
        Z25 = Z0 - 1j * self.W0 / 2
        Z15 = Z25 - self.H2
        Z1 = Z2 - 1j * self.W2
        Z26 = Z1 - 1j * self.W3
        Z12 = Z2 - self.H2
        Z13 = Z12 - 1j * self.W2
        Z14 = Z13 - 1j * self.W3
        Z11 = Z12 + 1j * tan(alpha / 2) * self.H2
        Z16 = Z15 - 1j * tan(alpha / 2) * self.H2

        # Draw the left side with center P2, and X axis =(P2,P5), Y axis=(P2,P10)
        Z3 = self.W4 * exp(1j * (pi / 2 - alpha)) + Z2
        Z4 = (self.W4 + self.W5) * exp(1j * (pi / 2 - alpha)) + Z2
        Z5 = (Rext - self.H1) * exp(1j * self.W1 / 2)
        Z10 = (1j * self.H2) * exp(1j * (pi / 2 - alpha)) + Z2
        Z9 = (1j * self.H2 + self.W4) * exp(1j * (pi / 2 - alpha)) + Z2
        Z8 = (1j * self.H2 + self.W4 + self.W5) * exp(1j * (pi / 2 - alpha)) + Z2
        Z7 = (1j * self.H2 + L) * exp(1j * (pi / 2 - alpha)) + Z2

        # Draw the right side with center P25, X axis (P25,P23), Y axis(P25,P17)
        Z24 = self.W6 * exp(-1j * (pi / 2 - alpha)) + Z25
        Z23 = (self.W6 + self.W7) * exp(-1j * (pi / 2 - alpha)) + Z25
        Z22 = (Rext - self.H1) * exp(-1j * self.W1 / 2)
        Z17 = (-1j * self.H2) * exp(-1j * (pi / 2 - alpha)) + Z25
        Z18 = (-1j * self.H2 + self.W6) * exp(-1j * (pi / 2 - alpha)) + Z25
        Z19 = (-1j * self.H2 + self.W6 + self.W7) * exp(-1j * (pi / 2 - alpha)) + Z25
        Z20 = (-1j * self.H2 + L) * exp(-1j * (pi / 2 - alpha)) + Z25

        # Z6 is the intersection of the line [Z7,Z10] and Circle centre
        # (0,0) radius Rext - H1
        Zint = inter_line_circle(Z7, Z10, Rext - self.H1)

        # Select the point with Re(Z) > 0
        if Zint[0].real > 0:
            Z6 = Zint[0]
        else:
            Z6 = Zint[1]
        Z21 = Z6.conjugate()

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        point_dict["Z7"] = Z7
        point_dict["Z8"] = Z8
        point_dict["Z9"] = Z9
        point_dict["Z10"] = Z10
        point_dict["Z11"] = Z11
        point_dict["Z12"] = Z12
        point_dict["Z13"] = Z13
        point_dict["Z14"] = Z14
        point_dict["Z15"] = Z15
        point_dict["Z16"] = Z16
        point_dict["Z17"] = Z17
        point_dict["Z18"] = Z18
        point_dict["Z19"] = Z19
        point_dict["Z20"] = Z20
        point_dict["Z21"] = Z21
        point_dict["Z22"] = Z22
        point_dict["Z23"] = Z23
        point_dict["Z24"] = Z24
        point_dict["Z25"] = Z25
        point_dict["Z26"] = Z26

        return point_dict
    from numpy import exp, pi, cos, sin, tan

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Line) needed to plot the Hole.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object
        alpha : float
            Angle to rotate the hole (Default value = 0) [rad]
        delta : complex
            Complex to translate the hole (Default value = 0)
        is_simplified : bool
           True to avoid line superposition

        Returns
        -------
        surf_list: list
            List of SurfLine needed to draw the HoleM51

        """
        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        vent_label = lam_label + "_" + surf_type + "_R" + str(R_id) + "-"
        mag_label = lam_label + "_" + HOLEM_LAB + "_R" + str(R_id) + "-"

        Rext = self.get_Rext()

        # Get all the points
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z8 = point_dict["Z8"]
        Z9 = point_dict["Z9"]
        Z11 = point_dict["Z11"]
        Z13 = point_dict["Z13"]
        Z14 = point_dict["Z14"]
        Z16 = point_dict["Z16"]
        Z18 = point_dict["Z18"]
        Z19 = point_dict["Z19"]
        Z21 = point_dict["Z21"]
        Z22 = point_dict["Z22"]
        Z23 = point_dict["Z23"]
        Z24 = point_dict["Z24"]
        Z25 = point_dict["Z25"]
        Z26 = point_dict["Z26"]

        surf_list = list()
        # Create all the surfaces for all the cases
        # Air surface bore around magnet_0
        curve_list = list()
        curve_list.append(Arc1(Z21, Z22, Rext - self.H1))
        curve_list.append(Segment(Z22, Z23))
        curve_list.append(Segment(Z23, Z19))
        curve_list.append(Segment(Z19, Z21))
        point_ref = (Z21 + Z22 + Z23 + Z19) / 4
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Surface for magnet_0
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z24, Z18))
            curve_list.append(Segment(Z19, Z23))
        else:
            curve_list.append(Segment(Z24, Z18))
            curve_list.append(Segment(Z18, Z19))
            curve_list.append(Segment(Z19, Z23))
            curve_list.append(Segment(Z23, Z24))
        point_ref = (Z24 + Z18 + Z19 + Z23) / 4

        S2 = SurfLine(line_list=curve_list, label=mag_label + "T0-S0", point_ref=point_ref)

        # Air surface between magnet_0 and magnet_1
        curve_list = list()
        curve_list.append(Segment(Z24, Z25))
        curve_list.append(Segment(Z25, Z26))
        curve_list.append(Segment(Z26, Z14))
        curve_list.append(Segment(Z14, Z16))
        curve_list.append(Segment(Z16, Z18))
        curve_list.append(Segment(Z18, Z24))
        point_ref = (Z25 + Z16) / 2
        S3 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Surface for magnet_1
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z1, Z13))
            curve_list.append(Segment(Z14, Z26))
        else:
            curve_list.append(Segment(Z26, Z1))
            curve_list.append(Segment(Z1, Z13))
            curve_list.append(Segment(Z13, Z14))
            curve_list.append(Segment(Z14, Z26))
        point_ref = (Z26 + Z1 + Z13 + Z14) / 4
        S4 = SurfLine(line_list=curve_list, label=mag_label + "T1-S0", point_ref=point_ref)

        # Air surface between magnet_1 and magnet_2
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z9))
        curve_list.append(Segment(Z9, Z11))
        curve_list.append(Segment(Z11, Z13))
        curve_list.append(Segment(Z13, Z1))
        point_ref = (Z11 + Z2) / 2
        S5 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Surface for magnet_2
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z4, Z8))
            curve_list.append(Segment(Z9, Z3))
        else:
            curve_list.append(Segment(Z4, Z8))
            curve_list.append(Segment(Z8, Z9))
            curve_list.append(Segment(Z9, Z3))
            curve_list.append(Segment(Z3, Z4))
        point_ref = (Z4 + Z8 + Z9 + Z3) / 4

        S6 = SurfLine(line_list=curve_list, label=mag_label + "T2-S0", point_ref=point_ref)

        # Air surface bore around magnet_2
        curve_list = list()
        curve_list.append(Arc1(Z5, Z6, Rext - self.H1))
        curve_list.append(Segment(Z6, Z8))
        curve_list.append(Segment(Z8, Z4))
        curve_list.append(Segment(Z4, Z5))
        point_ref = (Z4 + Z5 + Z6 + Z8) / 4
        S7 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface bore around magnet_2 (no magnet_2 and magnet_1)
        curve_list = list()
        curve_list.append(Arc1(Z5, Z6, Rext - self.H1))
        curve_list.append(Segment(Z6, Z11))
        curve_list.append(Segment(Z11, Z13))
        curve_list.append(Segment(Z13, Z1))
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z5))
        point_ref = (Z2 + Z11) / 2
        S8 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface bore around magnet_0 (no magnet_0 and magnet_1)
        curve_list = list()
        curve_list.append(Arc1(Z21, Z22, Rext - self.H1))
        curve_list.append(Segment(Z22, Z25))
        curve_list.append(Segment(Z25, Z26))
        curve_list.append(Segment(Z26, Z14))
        curve_list.append(Segment(Z14, Z16))
        curve_list.append(Segment(Z16, Z21))
        point_ref = (Z25 + Z16) / 2
        S9 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface bore around magnet_1 (no magnet_1 and magnet_0 and magnet_2)
        curve_list = list()
        curve_list.append(Segment(Z24, Z25))
        curve_list.append(Segment(Z25, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z9))
        curve_list.append(Segment(Z9, Z11))
        curve_list.append(Segment(Z11, Z16))
        curve_list.append(Segment(Z16, Z18))
        curve_list.append(Segment(Z18, Z24))
        point_ref = (Z1 + Z13) / 2
        S10 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface bore around magnet_1 (no magnet_1 and no magnet_0 and magnet_2)
        curve_list = list()
        curve_list.append(Arc1(Z21, Z22, Rext - self.H1))
        curve_list.append(Segment(Z22, Z25))
        curve_list.append(Segment(Z25, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z9))
        curve_list.append(Segment(Z9, Z11))
        curve_list.append(Segment(Z11, Z16))
        curve_list.append(Segment(Z16, Z21))
        point_ref = (Z1 + Z13) / 2
        S11 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface bore around magnet_1 (no magnet_1 and magnet_0 and no magnet_2)
        curve_list = list()
        curve_list.append(Arc1(Z5, Z6, Rext - self.H1))
        curve_list.append(Segment(Z6, Z11))
        curve_list.append(Segment(Z11, Z16))
        curve_list.append(Segment(Z16, Z18))
        curve_list.append(Segment(Z18, Z24))
        curve_list.append(Segment(Z24, Z25))
        curve_list.append(Segment(Z25, Z2))
        curve_list.append(Segment(Z2, Z5))
        point_ref = (Z1 + Z13) / 2
        S12 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface No magnet
        curve_list = list()
        curve_list.append(Arc1(Z5, Z6, Rext - self.H1))
        curve_list.append(Segment(Z6, Z11))
        curve_list.append(Segment(Z11, Z16))
        curve_list.append(Segment(Z16, Z21))
        curve_list.append(Arc1(Z21, Z22, Rext - self.H1))
        curve_list.append(Segment(Z22, Z25))
        curve_list.append(Segment(Z25, Z2))
        curve_list.append(Segment(Z2, Z5))
        point_ref = (Z1 + Z13) / 2
        S13 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones
        if self.magnet_0 and self.magnet_1 and self.magnet_2:
            S1.label = vent_label + "T0-S0"  # Hole
            S3.label = vent_label + "T1-S0"  # Hole
            S5.label = vent_label + "T2-S0"  # Hole
            S7.label = vent_label + "T3-S0"  # Hole
            surf_list = [S1, S2, S3, S4, S5, S6, S7]
        elif not self.magnet_0 and self.magnet_1 and self.magnet_2:
            S9.label = vent_label + "T0-S0"  # Hole
            S5.label = vent_label + "T1-S0"  # Hole
            S7.label = vent_label + "T2-S0"  # Hole
            surf_list = [S9, S4, S5, S6, S7]
        elif self.magnet_0 and not self.magnet_1 and self.magnet_2:
            S1.label = vent_label + "T0-S0"  # Hole
            S10.label = vent_label + "T1-S0"  # Hole
            S7.label = vent_label + "T2-S0"  # Hole
            surf_list = [S1, S2, S10, S6, S7]
        elif not self.magnet_0 and not self.magnet_1 and self.magnet_2:
            S11.label = vent_label + "T0-S0"  # Hole
            S7.label = vent_label + "T1-S0"  # Hole
            surf_list = [S11, S6, S7]
        elif self.magnet_0 and self.magnet_1 and not self.magnet_2:
            S1.label = vent_label + "T0-S0"  # Hole
            S3.label = vent_label + "T1-S0"  # Hole
            S8.label = vent_label + "T2-S0"  # Hole
            surf_list = [S1, S2, S3, S4, S8]
        elif not self.magnet_0 and self.magnet_1 and not self.magnet_2:
            S9.label = vent_label + "T0-S0"  # Hole
            S8.label = vent_label + "T1-S0"  # Hole
            surf_list = [S9, S4, S8]
        elif self.magnet_0 and not self.magnet_1 and not self.magnet_2:
            S1.label = vent_label + "T0-S0"  # Hole
            S12.label = vent_label + "T1-S0"  # Hole
            surf_list = [S1, S2, S12]
        elif not self.magnet_0 and not self.magnet_1 and not self.magnet_2:
            S13.label = vent_label + "T0-S0"  # Hole
            surf_list = [S13]

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from numpy import pi
    from ....Methods.Slot.HoleM51 import *


    def check(self):
        """Check that the HoleM51 object is correct

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        None
        """

        # Check that everything is set
        if self.W0 is None:
            raise S51_NoneError("You must set W0 !")
        elif self.W1 is None:
            raise S51_NoneError("You must set W1 !")
        elif self.W2 is None:
            raise S51_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S51_NoneError("You must set W3 !")
        elif self.W4 is None:
            raise S51_NoneError("You must set W4 !")
        elif self.W5 is None:
            raise S51_NoneError("You must set W5 !")
        elif self.W6 is None:
            raise S51_NoneError("You must set W6 !")
        elif self.W7 is None:
            raise S51_NoneError("You must set W7 !")
        elif self.H0 is None:
            raise S51_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S51_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S51_NoneError("You must set H2 !")

        Rext = self.get_Rext()
        alpha = self.comp_alpha()

        if self.W0 < (self.W2 + self.W3):
            raise S51_WCheckError("You must have W2+W3 < W0")

        if Rext < self.H0 + self.H2:
            raise S51_RHCheckError("You must have H0+H2 < Rext")

        if alpha > pi / 2:
            raise S51_AlphaCheckError("You must have alpha < pi/2")
    from numpy import arctan, cos, sin


    def comp_alpha(self):
        """Compute the angle of the Hole (cf schematics)

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        alpha: float
            Angle of the Hole (cf schematics) [rad]

        """
        Rext = self.get_Rext()

        alpha = -arctan(
            2
            * (self.H0 - self.H1 * cos(0.5 * self.W1) + Rext * cos(0.5 * self.W1) - Rext)
            / (2.0 * self.H1 * sin(0.5 * self.W1) - 2 * Rext * sin(0.5 * self.W1) + self.W0)
        )

        return alpha
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM51
            a HoleM51 object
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
        S0 = Segment(point_dict["Z18"], point_dict["Z19"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["Z13"], point_dict["Z14"])
        mag_dict["magnet_1"] = S1.comp_normal()
        S2 = Segment(point_dict["Z8"], point_dict["Z9"])
        mag_dict["magnet_2"] = S2.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi
            mag_dict["magnet_2"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        (Rmin, Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        Rmax = Rext - self.H1
        Rmin = Rext - self.H0 - self.H2

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index == 0 and self.magnet_0:
            return self.W7 * self.H2
        if index == 1 and self.magnet_1:
            return self.W3 * self.H2
        if index == 2 and self.magnet_2:
            return self.W5 * self.H2
        return 0
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_width(self):
        """Compute the width of the Hole (cf schematics)

        Parameters
        ----------
        self : HoleM51
            A HoleM51 object

        Returns
        -------
        Whole: float
            Width of the Hole (cf schematics) [m]

        """

        Rext = self.get_Rext()
        return 2 * sin(self.W1 / 2) * (Rext - self.H1)
