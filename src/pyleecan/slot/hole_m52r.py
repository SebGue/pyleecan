    from numpy import exp, pi, cos, sin, tan
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM52R
            A HoleM52R object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rext = self.get_Rext()

        alpha1 = self.comp_alpha()
        Z1 = (Rext - self.H0) * exp(1j * alpha1 / 2)  # top corner of void
        Z9 = (Rext - self.H0) * exp(-1j * alpha1 / 2)

        Z0 = (Z1 + Z9) / 2  # middle of magnet at top
        Z5 = Z0 - self.H1  # middle of magnet at bottom

        Z4 = Z5 + 1j * self.W0 / 2  # bottom corner of magnet hole
        Z6 = Z4.conjugate()

        Z3 = Z4 + self.H2
        Z7 = Z3.conjugate()

        Z2 = Z3 + 1j * self.W1  # bottom corner of void
        Z8 = Z2.conjugate()

        Z11 = Z3 + (self.H1 - self.H2)  # top corner of magnet
        Z10 = Z7 + (self.H1 - self.H2)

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

        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import exp

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import HOLEV_LAB, HOLEM_LAB


    def build_geometry(self, alpha=0, delta=0, is_simplified=False):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object
        alpha : float
            Angle to rotate the slot (Default value = 0) [rad]
        delta : complex
            Complex to translate the slot (Default value = 0)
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

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]
        Z9 = point_dict["Z9"]
        Z10 = point_dict["Z10"]
        Z11 = point_dict["Z11"]

        # modify points for void radius in case
        is_radius = False
        if self.R0 > 0:
            if self.R0 < (self.H1 - self.H2) and self.R0 < self.W1:
                is_radius = True
                Z1R = Z1 - 1j * self.R0
                Z1L = Z1 - self.R0
                Z9L = Z9 + 1j * self.R0
                Z9R = Z9 - self.R0

            else:
                self.get_logger().warning("Radius R0 enforced to 0.")

        # Creation of the air curve
        curve_list = list()
        if is_radius:
            curve_list.append(Arc1(Z1R, Z1L, self.R0))
        curve_list.append(Segment(Z1L if is_radius else Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z11))
        curve_list.append(Segment(Z11, Z1R if is_radius else Z1))
        point_ref = (Z1 + Z2 + Z3 + Z11) / 4
        S1 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Creation of the magnet curve
        curve_list = list()
        if is_simplified:
            curve_list.append(Segment(Z3, Z11))
            curve_list.append(Segment(Z7, Z10))
        else:
            curve_list.append(Segment(Z4, Z11))
            curve_list.append(Segment(Z11, Z10))
            curve_list.append(Segment(Z10, Z6))
            curve_list.append(Segment(Z6, Z4))
        point_ref = (Z11 + Z4 + Z6 + Z10) / 4
        S2 = SurfLine(line_list=curve_list, label=mag_label + "T0-S0", point_ref=point_ref)

        # Creation of the second air curve
        curve_list = list()
        curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z9R if is_radius else Z9))
        if is_radius:
            curve_list.append(Arc1(Z9R, Z9L, self.R0))
        curve_list.append(Segment(Z9L if is_radius else Z9, Z10))
        curve_list.append(Segment(Z10, Z7))
        point_ref = (Z7 + Z8 + Z9 + Z10) / 4
        S3 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Area with no magnet (S1 + S2 + S3)
        curve_list = list()
        if is_radius:
            curve_list.append(Arc1(Z1R, Z1L, self.R0))
        curve_list.append(Segment(Z1L if is_radius else Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        if self.H2 > 0:
            curve_list.append(Segment(Z3, Z4))
        curve_list.append(Segment(Z4, Z6))
        if self.H2 > 0:
            curve_list.append(Segment(Z6, Z7))
        curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z9R if is_radius else Z9))
        if is_radius:
            curve_list.append(Arc1(Z9R, Z9L, self.R0))
        curve_list.append(Segment(Z9L if is_radius else Z9, Z1R if is_radius else Z1))
        point_ref = (Z11 + Z4 + Z6 + Z10) / 4
        S4 = SurfLine(line_list=curve_list, point_ref=point_ref)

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
    # -*- coding: utf-8 -*-
    from numpy import pi, sqrt, angle

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM52R import *


    def check(self):
        """Check that the HoleM52 object is correct

        Parameters
        ----------
        self : HoleM52R
            A HoleM52R object

        Returns
        -------
        None

        Raises
        -------
        S52R_H12CheckError
            You must have H2 < H1
        S52R_alphaCheckError
            The teeth are too wide for the lamination (reduce W3 or H0)
        S52R_W1CheckError
            W1 is <=0, you must reduce W0 or W3
        """

        # Check that everything is set
        if self.W0 is None:
            raise S52R_NoneError("You must set W0 !")
        elif self.W1 is None:
            raise S52R_NoneError("You must set W1 !")
        elif self.H0 is None:
            raise S52R_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S52R_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S52R_NoneError("You must set H2 !")
        elif self.R0 is None:
            raise S52R_NoneError("You must set R0 !")

        if self.H2 >= self.H1:
            raise S52R_H12CheckError("You must have H2 < H1")

        if self.R0 >= self.H1:
            raise S52R_R0CheckError("You must have R0 < H1")

        if self.R0 >= self.H1 - self.H2:
            raise S52R_R0CheckError("You must have R0 < H1")

        h = self.H1 - self.H2
        w = self.W0 + self.W1
        Z2 = sqrt((self.get_Rext() - self.H0) ** 2 - h**2) - h + 1j * w / 2

        if angle(Z2) >= pi / self.Zh:
            raise S52R_widthCheckError(
                "The hole is too wide for the lamination (reduce W1, H0 or W0)"
            )
    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi


    def comp_alpha(self):
        """The opening angle incl. W1 width and a Rext - H0 radius

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object

        Returns
        -------
        alpha: float
            Angle between P1 and P9 (cf schematics) [rad]

        """
        Rext = self.get_Rext()

        alpha = 2 * arcsin((2 * self.W1 + self.W0) / (2 * (Rext - self.H0)))

        return alpha
