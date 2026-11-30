    from numpy import exp, pi, cos, sin, tan
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rext = self.get_Rext()

        alpha1 = self.comp_alpha()
        Z1 = (Rext - self.H0) * exp(1j * alpha1 / 2)
        Z9 = (Rext - self.H0) * exp(-1j * alpha1 / 2)

        Z0 = (Z1 + Z9) / 2
        Z5 = Z0 - self.H1

        Z4 = Z5 + 1j * self.W0 / 2
        Z6 = Z4.conjugate()

        Z3 = Z4 + self.H2
        Z7 = Z3.conjugate()

        W1 = self.comp_W1()
        Z2 = Z3 + 1j * W1
        Z8 = Z2.conjugate()

        Z11 = Z3 + (self.H1 - self.H2)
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

        # Creation of the air curve
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        curve_list.append(Segment(Z3, Z11))
        curve_list.append(Segment(Z11, Z1))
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
        curve_list.append(Segment(Z8, Z9))
        curve_list.append(Segment(Z9, Z10))
        curve_list.append(Segment(Z10, Z7))
        point_ref = (Z7 + Z8 + Z9 + Z10) / 4
        S3 = SurfLine(line_list=curve_list, point_ref=point_ref)

        # Area with no magnet (S1 + S2 + S3)
        curve_list = list()
        curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        if self.H2 > 0:
            curve_list.append(Segment(Z3, Z4))
        curve_list.append(Segment(Z4, Z6))
        if self.H2 > 0:
            curve_list.append(Segment(Z6, Z7))
        curve_list.append(Segment(Z7, Z8))
        curve_list.append(Segment(Z8, Z9))
        curve_list.append(Segment(Z9, Z1))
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

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.HoleM52 import *


    def check(self):
        """Check that the HoleM52 object is correct

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object

        Returns
        -------
        None

        Raises
        -------
        S52_H12CheckError
            You must have H2 < H1
        S52_alphaCheckError
            The teeth are too wide for the lamination (reduce W3 or H0)
        S52_W1CheckError
            W1 is <=0, you must reduce W0 or W3
        """

        # Check that everything is set
        if self.W0 is None:
            raise S52_NoneError("You must set W0 !")
        elif self.W3 is None:
            raise S52_NoneError("You must set W3 !")
        elif self.H0 is None:
            raise S52_NoneError("You must set H0 !")
        elif self.H1 is None:
            raise S52_NoneError("You must set H1 !")
        elif self.H2 is None:
            raise S52_NoneError("You must set H2 !")

        if self.H2 >= self.H1:
            raise S52_H12CheckError("You must have H2 < H1")

        alpha = self.comp_alpha()
        if alpha <= 0:
            raise S52_alphaCheckError(
                "The teeth are too wide for the lamination (reduce W3 or H0)"
            )

        W1 = self.comp_W1()
        if W1 <= 0:
            raise S52_W1CheckError("W1 is <=0, you must reduce W0 or W3")
    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi


    def comp_alpha(self):
        """The opening angle with a W3 teeth width and Rext - H0 radius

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

        alpha_tooth = 2 * arcsin(self.W3 / (2 * (Rext - self.H0)))
        slot_pitch = 2 * pi / self.Zh

        return slot_pitch - alpha_tooth
    from numpy import pi
    from ....Classes.Segment import Segment


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : HoleM52
            a HoleM52 object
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
        S0 = Segment(point_dict["Z4"], point_dict["Z6"])
        mag_dict["magnet_0"] = S0.comp_normal()

        if not is_north:
            mag_dict["magnet_0"] += pi

        if self.magnetization_dict_offset is not None:
            for key, value in self.magnetization_dict_offset:
                mag_dict[key] += value

        return mag_dict
    # -*- coding: utf-8 -*-

    from numpy import exp


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole [m]

        """

        Rext = self.get_Rext()

        Rmax = Rext - self.H0

        alpha = self.comp_alpha()
        Z1 = (Rext - self.H0) * exp(1j * alpha / 2)
        Z5 = Z1.real - self.H1
        Rmin = abs(Z5)

        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-

    from numpy import exp, pi, tan


    def comp_surface(self):
        """Compute the surface of the Hole

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object

        Returns
        -------
        S: float
            Surface of the Hole. [m**2]

        """

        Rext = self.get_Rext()

        alpha = self.comp_alpha()

        # Angle between (P1,P2) and (0,P0) is slot_pitch /2
        # It is also the angle (P1,P2,S)
        hsp = pi / self.Zh  # Half Slot Pitch

        # Distance P1,P9
        D19 = ((Rext - self.H0) * exp(1j * alpha / 2)).imag * 2

        # S is the intersectioni between (P1,P9) and the parallel to x passing by P2
        D1S = tan(hsp) * (self.H1 - self.H2)

        W1 = D19 / 2.0 - D1S - self.W0 / 2.0

        Smag = self.comp_surface_magnets()
        # Two air trapeze area
        Strap = ((D19 / 2.0 - self.W0 / 2.0) + W1) * (self.H1 - self.H2)

        return Smag + Strap
    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM52
            A HoleM52 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index == 0 and self.magnet_0:
            return self.W0 * self.H1
        return 0
