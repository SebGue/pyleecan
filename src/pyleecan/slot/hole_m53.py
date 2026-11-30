    from numpy import cos, exp, sin
    from ....Functions.Geometry.inter_line_circle import inter_line_circle
    from ....Methods.Slot.HoleM53 import Slot53InterError


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """
        Rext = self.get_Rext()

        Z7 = Rext - self.H0 - 1j * self.W1 / 2
        Z6 = Z7 - 1j * (self.H2 - self.H3) * cos(self.W4)
        Z8 = Z7 + (self.H2 - self.H3) * sin(self.W4)

        # Compute the coordinate in the ref of Z6 with rotation -W4
        Z5 = self.W2 * exp(-1j * self.W4) + Z6
        Z4 = (self.W2 - 1j * self.H3) * exp(-1j * self.W4) + Z6
        Z3 = (self.W2 + self.W3 - 1j * self.H3) * exp(-1j * self.W4) + Z6
        Z2 = (self.W2 + self.W3) * exp(-1j * self.W4) + Z6
        Z9 = (self.W2 + 1j * (self.H2 - self.H3)) * exp(-1j * self.W4) + Z6
        Z10 = (self.W2 + self.W3 + 1j * (self.H2 - self.H3)) * exp(-1j * self.W4) + Z6

        # Z1 and Z11 are defined as intersection between line and circle
        Zlist = inter_line_circle(Z8, Z10, Rext - self.H1)
        if len(Zlist) == 2 and Zlist[0].imag < 0 and Zlist[0].real > 0:
            Z11 = Zlist[0]
        elif len(Zlist) == 2 and Zlist[1].imag < 0 and Zlist[1].real > 0:
            Z11 = Zlist[1]
        else:
            raise Slot53InterError("ERROR: Slot 53, Can't find Z11 coordinates")

        Zlist = inter_line_circle(Z2, Z6, Rext - self.H1)
        if len(Zlist) == 2 and Zlist[0].imag < 0 and Zlist[0].real > 0:
            Z1 = Zlist[0]
        elif len(Zlist) == 2 and Zlist[1].imag < 0 and Zlist[1].real > 0:
            Z1 = Zlist[1]
        else:
            raise Slot53InterError("ERROR: Slot 53, Can't find Z1 coordinates")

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
        point_dict["Z1s"] = Z1.conjugate()
        point_dict["Z2s"] = Z2.conjugate()
        point_dict["Z3s"] = Z3.conjugate()
        point_dict["Z4s"] = Z4.conjugate()
        point_dict["Z5s"] = Z5.conjugate()
        point_dict["Z6s"] = Z6.conjugate()
        point_dict["Z7s"] = Z7.conjugate()
        point_dict["Z8s"] = Z8.conjugate()
        point_dict["Z9s"] = Z9.conjugate()
        point_dict["Z10s"] = Z10.conjugate()
        point_dict["Z11s"] = Z11.conjugate()
        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import cos, exp, sin

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Segment) needed to plot the Hole.
        The ending point of a curve is the starting point of the next curve in the
        list

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
        is_simplified : bool
           True to avoid line superposition

        Returns
        -------
        surf_list: list
            List of Magnet Surface and Air Surface on the slot

        """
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

        Z1s = point_dict["Z1s"]
        Z2s = point_dict["Z2s"]
        Z3s = point_dict["Z3s"]
        Z4s = point_dict["Z4s"]
        Z5s = point_dict["Z5s"]
        Z6s = point_dict["Z6s"]
        Z7s = point_dict["Z7s"]
        Z8s = point_dict["Z8s"]
        Z9s = point_dict["Z9s"]
        Z10s = point_dict["Z10s"]
        Z11s = point_dict["Z11s"]
        Rext = self.get_Rext()

        # Air surface with magnet_0
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z10))
        curve_list.append(Segment(Z10, Z11))
        curve_list.append(
            Arc1(begin=Z11, end=Z1, radius=-Rext + self.H1, is_trigo_direction=False)
        )
        point_ref = (Z1 + Z2 + Z10 + Z11) / 4
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # magnet_0 surface
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z5, Z9))
            curve_list.append(Segment(Z2, Z10))
        else:
            curve_list.append(Segment(Z3, Z4))
            curve_list.append(Segment(Z4, Z9))
            curve_list.append(Segment(Z9, Z10))
            curve_list.append(Segment(Z10, Z3))
        point_ref = (Z3 + Z4 + Z9 + Z10) / 4

        S2 = SurfLine(line_list=curve_list, label=mag_label + "T0-S0", point_ref=point_ref)

        # Air suface with magnet_0 and W1 > 0
        curve_list = list()
        if self.W2 > 0:
            curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z7))
        curve_list.append(Segment(Z7, Z8))
        if self.W2 > 0:
            curve_list.append(Segment(Z8, Z9))
            curve_list.append(Segment(Z9, Z5))
            point_ref = (Z5 + Z6 + Z7 + Z8 + Z9) / 5
        else:
            curve_list.append(Segment(Z8, Z6))
            point_ref = (Z6 + Z7 + Z8) / 3
        S3 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air surface with magnet_1
        curve_list = list()
        curve_list.append(Segment(Z1s, Z2s))
        curve_list.append(Segment(Z2s, Z10s))
        curve_list.append(Segment(Z10s, Z11s))
        curve_list.append(Arc1(Z11s, Z1s, Rext - self.H1, is_trigo_direction=True))
        point_ref = (Z1s + Z2s + Z10s + Z11s) / 4
        S4 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # magnet_1 surface
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z5s, Z9s))
            curve_list.append(Segment(Z2s, Z10s))
        else:
            curve_list.append(Segment(Z3s, Z4s))
            curve_list.append(Segment(Z4s, Z9s))
            curve_list.append(Segment(Z9s, Z10s))
            curve_list.append(Segment(Z10s, Z3s))
        point_ref = (Z3s + Z4s + Z9s + Z10s) / 4
        S5 = SurfLine(line_list=curve_list, label=mag_label + "T1-S0", point_ref=point_ref)

        # Air suface with magnet_1 and W1 > 0
        curve_list = list()
        if self.W2 > 0:
            curve_list.append(Segment(Z5s, Z6s))
        curve_list.append(Segment(Z6s, Z7s))
        curve_list.append(Segment(Z7s, Z8s))
        if self.W2 > 0:
            curve_list.append(Segment(Z8s, Z9s))
            curve_list.append(Segment(Z9s, Z5s))
            point_ref = (Z5s + Z6s + Z7s + Z8s + Z9s) / 5
        else:
            curve_list.append(Segment(Z8s, Z6s))
            point_ref = (Z6s + Z7s + Z8s) / 3
        S6 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Air with both magnet and W1 = 0
        curve_list = list()
        if self.W2 > 0:
            curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z6s))
        if self.W2 > 0:
            curve_list.append(Segment(Z6s, Z5s))
        curve_list.append(Segment(Z5s, Z9s))
        if self.W2 > 0:
            curve_list.append(Segment(Z9s, Z8s))
            curve_list.append(Segment(Z8s, Z9))
        curve_list.append(Segment(Z9, Z5))
        point_ref = (Z6 + Z6s + Z8) / 3
        S7 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # first hole without magnet_0 and W1 > 0
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        if self.H3 > 0:
            curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z4))
        if self.H3 > 0:
            curve_list.append(Segment(Z4, Z5))
        if self.W2 > 0:
            curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z7))
        curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z11))
        curve_list.append(Arc1(Z11, Z1, -Rext + self.H1, is_trigo_direction=False))
        point_ref = (Z3 + Z4 + Z9 + Z10) / 4
        S8 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # second hole without magnet_1 and W1 > 0
        curve_list = list()
        curve_list.append(Segment(Z1s, Z2s))
        if self.H3 > 0:
            curve_list.append(Segment(Z2s, Z3s))
        curve_list.append(Segment(Z3s, Z4s))
        if self.H3 > 0:
            curve_list.append(Segment(Z4s, Z5s))
        if self.W2 > 0:
            curve_list.append(Segment(Z5s, Z6s))
        curve_list.append(Segment(Z6s, Z7s))
        curve_list.append(Segment(Z7s, Z8s))
        curve_list.append(Segment(Z8s, Z11s))
        curve_list.append(Arc1(Z11s, Z1s, -Rext + self.H1, is_trigo_direction=False))
        point_ref = (Z3s + Z4s + Z9s + Z10s) / 4
        S9 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # No magnet_1 and W1 = 0
        curve_list = list()
        curve_list.append(Segment(Z1s, Z2s))
        if self.H3 > 0:
            curve_list.append(Segment(Z2s, Z3s))
        curve_list.append(Segment(Z3s, Z4s))
        if self.H3 > 0:
            curve_list.append(Segment(Z4s, Z5s))
        if self.W2 > 0:
            curve_list.append(Segment(Z5s, Z6s))
        curve_list.append(Segment(Z6s, Z6))
        if self.W2 > 0:
            curve_list.append(Segment(Z6, Z5))
        curve_list.append(Segment(Z5, Z9))
        if self.W2 > 0:
            curve_list.append(Segment(Z9, Z8))
        curve_list.append(Segment(Z8s, Z11s))
        curve_list.append(Arc1(Z11s, Z1s, -Rext + self.H1, is_trigo_direction=False))
        point_ref = (Z3s + Z4s + Z9s + Z10s) / 4
        S10 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # No magnet_0 and W1 = 0
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        if self.H3 > 0:
            curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z4))
        if self.H3 > 0:
            curve_list.append(Segment(Z4, Z5))
        if self.W2 > 0:
            curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z6s))
        if self.W2 > 0:
            curve_list.append(Segment(Z6s, Z5s))
        curve_list.append(Segment(Z5s, Z9s))
        if self.W2 > 0:
            curve_list.append(Segment(Z9s, Z8s))
        curve_list.append(Segment(Z8, Z11))
        curve_list.append(Arc1(Z11, Z1, -Rext + self.H1, is_trigo_direction=False))
        point_ref = (Z3 + Z4 + Z9 + Z10) / 4
        S11 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # No magnet and W1 = 0
        curve_list = list()
        curve_list.append(Arc1(Z1, Z11, Rext - self.H1, is_trigo_direction=True))
        curve_list.append(Segment(Z11, Z8))
        curve_list.append(Segment(Z8, Z11s))
        curve_list.append(Arc1(Z11s, Z1s, Rext - self.H1, is_trigo_direction=True))
        curve_list.append(Segment(Z1s, Z2s))
        if self.H3 > 0:
            curve_list.append(Segment(Z2s, Z3s))
        curve_list.append(Segment(Z3s, Z4s))
        if self.H3 > 0:
            curve_list.append(Segment(Z4s, Z5s))
        if self.W2 > 0:
            curve_list.append(Segment(Z5s, Z6s))
        curve_list.append(Segment(Z6s, Z6))
        if self.W2 > 0:
            curve_list.append(Segment(Z6, Z5))
        if self.H3 > 0:
            curve_list.append(Segment(Z5, Z4))
        curve_list.append(Segment(Z4, Z3))
        if self.H3 > 0:
            curve_list.append(Segment(Z3, Z2))
        curve_list.append(Segment(Z2, Z1))

        point_ref = (Z6 + Z8 + Z6s) / 3
        S12 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones
        if self.magnet_0 and self.magnet_1 and self.W1 > 0:
            S1.label = vent_label + "T0-S0"  # Hole
            S3.label = vent_label + "T1-S0"  # Hole
            S6.label = vent_label + "T2-S0"  # Hole
            S4.label = vent_label + "T3-S0"  # Hole
            surf_list = [S1, S2, S3, S6, S5, S4]
        elif self.magnet_0 and self.magnet_1 and self.W1 == 0:
            S1.label = vent_label + "T0-S0"  # Hole
            S7.label = vent_label + "T1-S0"  # Hole
            S4.label = vent_label + "T2-S0"  # Hole
            surf_list = [S1, S2, S7, S5, S4]
        elif self.magnet_0 and not self.magnet_1 and self.W1 > 0:
            S1.label = vent_label + "T0-S0"  # Hole
            S3.label = vent_label + "T1-S0"  # Hole
            S9.label = vent_label + "T2-S0"  # Hole
            surf_list = [S1, S2, S3, S9]
        elif self.magnet_0 and not self.magnet_1 and self.W1 == 0:
            S1.label = vent_label + "T0-S0"  # Hole
            S10.label = vent_label + "T1-S0"  # Hole
            surf_list = [S1, S2, S10]
        elif not self.magnet_0 and self.magnet_1 and self.W1 > 0:
            S8.label = vent_label + "T0-S0"  # Hole
            S6.label = vent_label + "T1-S0"  # Hole
            S4.label = vent_label + "T2-S0"  # Hole
            surf_list = [S8, S6, S5, S4]
        elif not self.magnet_0 and self.magnet_1 and self.W1 == 0:
            S11.label = vent_label + "T0-S0"  # Hole
            S4.label = vent_label + "T2-S0"  # Hole
            surf_list = [S11, S5, S4]
        elif not self.magnet_0 and not self.magnet_1 and self.W1 > 0:
            S8.label = vent_label + "T0-S0"  # Hole
            S9.label = vent_label + "T1-S0"  # Hole
            surf_list = [S8, S9]
        elif not self.magnet_0 and not self.magnet_1 and self.W1 == 0:
            S12.label = vent_label + "T0-S0"  # Hole
            surf_list = [S12]

        # Apply the transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM53 import *


    def check(self):
        """Check that the HoleM53 object is correct

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object

        Returns
        -------
        None

        Raises
        -------
        S53_Rext0CheckError
            You must have H0 < Rext
        S53_Rext1CheckError
            You must have H1 < Rext
        S53_W4CheckError
            You must have W4 < pi/2
        S53_W5CheckError
            You must have W5 >=0
        """

        # Check that everything is set
        if self.W1 is None:
            raise S53_NoneError("You must set W1 !")
        elif self.W2 is None:
            raise S53_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S53_NoneError("You must set W3 !")
        elif self.W4 is None:
            raise S53_NoneError("You must set W4 !")
        elif self.H0 is None:
            raise S53_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S53_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S53_NoneError("You must set H2 !")
        elif self.H3 is None:
            raise S53_NoneError("You must set H3 !")

        Rext = self.get_Rext()

        if Rext <= self.H0:
            raise S53_Rext0CheckError("You must have H0 < Rext")

        if Rext <= self.H1:
            raise S53_Rext1CheckError("You must have H1 < Rext")

        if pi / 2 <= self.W4:
            raise S53_W4CheckError("You must have W4 < pi/2")

        if self.comp_W5() < 0:
            raise S53_W5CheckError("You must have W5 >=0")

        if self.H2 < self.H3:
            raise S53_W5CheckError("You must have H3 < H2")
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_alpha(self):
        """Compute the magnets angle of the slot type 53

        Parameters
        ----------
        self : HoleM53
            a HoleM53 object

        Returns
        -------
        alpha: float
            magnet angle [rad]
        """
        return pi / 2 - self.W4
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM53
            a HoleM53 object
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
        S0 = Segment(point_dict["Z4"], point_dict["Z3"])
        mag_dict["magnet_0"] = S0.comp_normal()
        S1 = Segment(point_dict["Z3s"], point_dict["Z4s"])
        mag_dict["magnet_1"] = S1.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi
            mag_dict["magnet_1"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import cos, exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        Rmax = Rext - self.H1
        Z7 = Rext - self.H0 - 1j * self.W1 / 2
        Z6 = Z7 - 1j * (self.H2 - self.H3) * cos(self.W4)
        Z4 = (self.W2 - 1j * self.H3) * exp(-1j * self.W4) + Z6

        Rmin = min(abs(Z7), abs(Z4))
        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM53
            A HoleM53 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        # all magnet has the same surface
        label = "magnet_" + str(index)
        if index in [0, 1] and getattr(self, label) is not None:
            return self.H2 * self.W3
        return 0
    # -*- coding: utf-8 -*-

    from numpy import exp, sin

    from ....Functions.Geometry.inter_line_circle import inter_line_circle
    from ....Methods.Slot.HoleM53 import Slot53InterError


    def comp_W5(self):
        """Compute the W5 width of the hole (cf schematics)

        Parameters
        ----------
        self : HoleM53
            a HoleM53 object

        Returns
        -------
        W5: float
            Cf schematics [m]
        Raises
        --------
        Slot53InterError
            ERROR: Slot 53, Can't find Z11 coordinates

        """

        Rext = self.get_Rext()

        Z7 = Rext - self.H0 - 1j * self.W1 / 2
        Z8 = Z7 + (self.H2 - self.H3) * sin(self.W4)
        Z10 = (self.W2 + self.W3) * exp(-1j * self.W4) + Z8

        # Z1 and Z11 are defined as intersection between line and circle
        Zlist = inter_line_circle(Z8, Z10, Rext - self.H1)
        if len(Zlist) == 2 and Zlist[0].imag < 0 and Zlist[0].real > 0:
            Z11 = Zlist[0]
        elif len(Zlist) == 2 and Zlist[1].imag < 0 and Zlist[1].real > 0:
            Z11 = Zlist[1]
        else:
            raise Slot53InterError("ERROR: Slot 53, Can't find Z11 coordinates")

        return abs(Z11 - Z8) - self.W2 - self.W3
