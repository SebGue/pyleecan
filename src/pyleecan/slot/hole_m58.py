    from numpy import sqrt, exp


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

        Z0 = Rext - self.H0
        Z2 = Z0 + 1j * (self.W0 / 2)
        Z1 = Z2 - 1j * self.W2
        Z12 = Z1 - 1j * self.W1
        Z11 = Z2 - 1j * self.W0
        Z5 = Z2 - self.H2
        Z6 = Z5 - 1j * self.W2
        Z7 = Z6 - 1j * self.W1
        Z8 = Z5 - 1j * self.W0

        Zc1 = (Rext - self.H1 - self.R0) * exp(1j * self.W3 / 2)

        # Z3 is the tangent point of the circle for (Z3,Z2)
        # (X3 - X2) * (X3 - Xc) + (Y3 - Y2) * (Y3 - Yc)
        # Z3 is on the circle
        # (X3 - Xc) ** 2 + (Y3 - Yc) ** 2 - R0 ** 2
        R0 = self.R0
        X2 = Z2.real
        Y2 = Z2.imag
        Xc = Zc1.real
        Yc = Zc1.imag
        # Solved with Sympy
        X3 = (
            R0**2 * X2
            - R0**2 * Xc
            - R0
            * Y2
            * sqrt(-(R0**2) + X2**2 - 2 * X2 * Xc + Xc**2 + Y2**2 - 2 * Y2 * Yc + Yc**2)
            + R0
            * Yc
            * sqrt(-(R0**2) + X2**2 - 2 * X2 * Xc + Xc**2 + Y2**2 - 2 * Y2 * Yc + Yc**2)
            + X2**2 * Xc
            - 2 * X2 * Xc**2
            + Xc**3
            + Xc * Y2**2
            - 2 * Xc * Y2 * Yc
            + Xc * Yc**2
        ) / (X2**2 - 2 * X2 * Xc + Xc**2 + Y2**2 - 2 * Y2 * Yc + Yc**2)
        Y3 = (
            R0**2 * Y2
            - R0**2 * Yc
            + R0
            * (X2 - Xc)
            * sqrt(-(R0**2) + X2**2 - 2 * X2 * Xc + Xc**2 + Y2**2 - 2 * Y2 * Yc + Yc**2)
            + X2**2 * Yc
            - 2 * X2 * Xc * Yc
            + Xc**2 * Yc
            + Y2**2 * Yc
            - 2 * Y2 * Yc**2
            + Yc**3
        ) / (X2**2 - 2 * X2 * Xc + Xc**2 + Y2**2 - 2 * Y2 * Yc + Yc**2)
        Z3 = X3 + 1j * Y3

        # Same for Z4
        X5 = Z5.real
        Y5 = Z5.imag
        X4 = (
            R0**2 * X5
            - R0**2 * Xc
            + R0
            * Y5
            * sqrt(-(R0**2) + X5**2 - 2 * X5 * Xc + Xc**2 + Y5**2 - 2 * Y5 * Yc + Yc**2)
            - R0
            * Yc
            * sqrt(-(R0**2) + X5**2 - 2 * X5 * Xc + Xc**2 + Y5**2 - 2 * Y5 * Yc + Yc**2)
            + X5**2 * Xc
            - 2 * X5 * Xc**2
            + Xc**3
            + Xc * Y5**2
            - 2 * Xc * Y5 * Yc
            + Xc * Yc**2
        ) / (X5**2 - 2 * X5 * Xc + Xc**2 + Y5**2 - 2 * Y5 * Yc + Yc**2)
        Y4 = (
            R0**2 * Y5
            - R0**2 * Yc
            - R0
            * (X5 - Xc)
            * sqrt(-(R0**2) + X5**2 - 2 * X5 * Xc + Xc**2 + Y5**2 - 2 * Y5 * Yc + Yc**2)
            + X5**2 * Yc
            - 2 * X5 * Xc * Yc
            + Xc**2 * Yc
            + Y5**2 * Yc
            - 2 * Y5 * Yc**2
            + Yc**3
        ) / (X5**2 - 2 * X5 * Xc + Xc**2 + Y5**2 - 2 * Y5 * Yc + Yc**2)
        Z4 = X4 + 1j * Y4

        Z9 = Z4.conjugate()
        Z10 = Z3.conjugate()
        Zc2 = Zc1.conjugate()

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
        point_dict["Zc1"] = Zc1
        point_dict["Zc2"] = Zc2

        return point_dict
    from numpy import exp, sqrt

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Segment) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : HoleM58
            A HoleM58 object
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

        # Get correct label for surfaces
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        vent_label = lam_label + "_" + surf_type + "_R" + str(R_id) + "-"
        mag_label = lam_label + "_" + HOLEM_LAB + "_R" + str(R_id) + "-"

        Rext = self.get_Rext()
        R0 = self.R0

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
        Zc1 = point_dict["Zc1"]
        Zc2 = point_dict["Zc2"]

        surf_list = list()

        surf_list = list()
        # Create all the surfaces for all the cases
        # Air surface Zc1 with magnet_0
        curve_list = list()
        if self.W2 > 0:
            curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Arc1(begin=Z3, end=Z4, radius=R0, is_trigo_direction=True))
        curve_list.append(Segment(Z4, Z5))
        if self.W2 > 0:
            curve_list.append(Segment(Z5, Z6))
        curve_list.append(Segment(Z6, Z1))
        point_ref = Zc1
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Magnet_0 surface
        curve_list = list()
        curve_list.append(Segment(Z1, Z6))
        curve_list.append(Segment(Z6, Z7))
        curve_list.append(Segment(Z7, Z12))
        curve_list.append(Segment(Z12, Z1))
        point_ref = (Z1 + Z6 + Z7 + Z12) / 4

        S2 = SurfLine(line_list=curve_list, label=mag_label + "T0-S0", point_ref=point_ref)

        # Air surface Zc2 with magnet_0
        curve_list = list()
        curve_list.append(Segment(Z12, Z7))
        if self.W2 + self.W1 < self.W0:
            curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z9))
        curve_list.append(Arc1(begin=Z9, end=Z10, radius=R0, is_trigo_direction=True))
        curve_list.append(Segment(Z10, Z11))
        if self.W2 + self.W1 < self.W0:
            curve_list.append(Segment(Z11, Z12))
        point_ref = Zc2
        S3 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Full surface, no magnet
        curve_list = list()
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Arc1(begin=Z3, end=Z4, radius=R0, is_trigo_direction=True))
        curve_list.append(Segment(Z4, Z5))
        curve_list.append(Segment(Z5, Z8))
        curve_list.append(Segment(Z8, Z9))
        curve_list.append(Arc1(begin=Z9, end=Z10, radius=R0, is_trigo_direction=True))
        curve_list.append(Segment(Z10, Z11))
        curve_list.append(Segment(Z11, Z2))
        point_ref = Rext - self.H0 - self.H2 / 2
        S4 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Create the surface list by selecting the correct ones
        if self.magnet_0:
            S1.label = vent_label + "T0-S0"  # Hole
            S3.label = vent_label + "T1-S0"  # Hole
            surf_list = [S1, S2, S3]
        else:
            S4.label = vent_label + "T0-S0"  # Hole
            surf_list = [S4]

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM58 import *


    def check(self):
        """Check that the HoleM58 object is correct

        Parameters
        ----------
        self : HoleM58
            A HoleM58 object

        Returns
        -------
        None

        Raises
        _______
        S58_WCheckError
            You must have W1+W2 <= W0
        """
        # Check that everything is set
        if self.W0 is None:
            raise S58_NoneError("You must set W0 !")
        elif self.W1 is None:
            raise S58_NoneError("You must set W1 !")
        elif self.W2 is None:
            raise S58_NoneError("You must set W2 !")
        elif self.W3 is None:
            raise S58_NoneError("You must set W3 !")
        elif self.R0 is None:
            raise S58_NoneError("You must set R0 !")
        elif self.H0 is None:
            raise S58_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S58_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S58_NoneError("You must set H2 !")

        Rext = self.get_Rext()

        if self.W0 < self.W1 + self.W2:
            raise S58_WCheckError("You must have W1+W2 <= W0")
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM58
            a HoleM58 object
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
        S0 = Segment(point_dict["Z6"], point_dict["Z7"])
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
