    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]
        Zw3 = point_dict["Zw3"]
        Zw4 = point_dict["Zw4"]

        Zw1s = point_dict["Zw1s"]
        Zw2s = point_dict["Zw2s"]
        Zw3s = point_dict["Zw3s"]
        Zw4s = point_dict["Zw4s"]

        # Creation of curve
        line_dict = dict()
        line_dict["1-2"] = Segment(Z1, Z2)
        if Z2 != Z3:
            line_dict["2-3"] = Segment(Z2, Z3)
        else:
            line_dict["2-3"] = None
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Arc1(Z4, Z5, abs(Z4))
        line_dict["5-6"] = Segment(Z5, Z6)
        if Z6 != Z7:
            line_dict["6-7"] = Segment(Z6, Z7)
        else:
            line_dict["6-7"] = None

        line_dict["7-8"] = Segment(Z7, Z8)
        line_dict["8-1"] = Arc1(Z8, Z1, -Rbo, is_trigo_direction=False)

        # Winding lines
        line_dict["w3-w4"] = Segment(Zw3, Zw4)
        line_dict["w4-w1"] = Segment(Zw4, Zw1)
        line_dict["w1-w2"] = Segment(Zw1, Zw2)
        line_dict["w2-w3"] = Segment(Zw2, Zw3)

        line_dict["w3s-w4s"] = Segment(Zw3s, Zw4s)
        line_dict["w4s-w1s"] = Segment(Zw4s, Zw1s)
        line_dict["w1s-w2s"] = Segment(Zw1s, Zw2s)
        line_dict["w2s-w3s"] = Segment(Zw2s, Zw3s)

        return line_dict
    # -*- coding: utf-8 -*-
    from numpy import pi, exp, arcsin


    def _comp_point_coordinate(self):
        """Compute the point coordinate needed to plot the Slot.

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates

        """

        Rbo = self.get_Rbo()
        hsp = pi / self.Zs  # Half slot pitch

        alpha2 = arcsin(self.W1 / (2 * Rbo))

        # Point used to define geometry of slot
        Z1 = Rbo * exp(-1j * hsp)
        Z1 = Z1 * exp(1j * hsp)
        Z1 = Z1 * exp(1j * alpha2)

        Z2 = Z1 - self.H1
        Z3 = Z2 - ((self.W1 - self.W0) / 2) * 1j
        Z4 = Z3 - self.H0

        # Zw are points used to define geometry of winding
        Zw1 = Z3 + self.W3 * 1j - self.H3
        Zw2 = Zw1 - self.H2
        Zw3 = Zw2 + self.W2 * 1j
        Zw4 = Zw1 + self.W2 * 1j

        # Set points in correct base with a rotation
        Z1 = Z1 * exp(-1j * hsp)
        Z2 = Z2 * exp(-1j * hsp)
        Z3 = Z3 * exp(-1j * hsp)
        Z4 = Z4 * exp(-1j * hsp)
        Zw1 = Zw1 * exp(-1j * hsp)
        Zw2 = Zw2 * exp(-1j * hsp)
        Zw3 = Zw3 * exp(-1j * hsp)
        Zw4 = Zw4 * exp(-1j * hsp)

        # symetry
        Z5 = Z4.conjugate()
        Z6 = Z3.conjugate()
        Z7 = Z2.conjugate()
        Z8 = Z1.conjugate()

        Zw1s = Zw1.conjugate()
        Zw2s = Zw2.conjugate()
        Zw3s = Zw3.conjugate()
        Zw4s = Zw4.conjugate()

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z5
        point_dict["Z6"] = Z6
        point_dict["Z7"] = Z7
        point_dict["Z8"] = Z8

        point_dict["Zw1"] = Zw1
        point_dict["Zw2"] = Zw2
        point_dict["Zw3"] = Zw3
        point_dict["Zw4"] = Zw4
        point_dict["Zw1s"] = Zw1s
        point_dict["Zw2s"] = Zw2s
        point_dict["Zw3s"] = Zw3s
        point_dict["Zw4s"] = Zw4s

        return point_dict
    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        curve_list: list
            A list of 7 Segment

        """

        line_dict = self._comp_line_dict()

        # Creation of curve
        curve_list = [
            line_dict["1-2"],
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
        ]
        return [line for line in curve_list if line is not None]
    from ....Classes.SurfLine import SurfLine
    from ....Methods.Slot.SlotW62 import S62_WindError
    from ....Functions.labels import WIND_LAB


    def build_geometry_active(self, Nrad, Ntan, is_simplified=False, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
        is_simplified : bool
            boolean to specify if the coincident lines are considered as one
            or different lines (Default value = False)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : complex
            complex for translation (Default value = 0)

        Returns
        -------
        surf_list: list
            List of surface delimiting the winding zone

        """

        if Nrad != 1 or Ntan != 2:
            raise S62_WindError("Slot 62 can use only for winding with Nrad=1 and Ntan=2")
        self.check()

        # get the name of the lamination
        lam_label = self.parent.get_label()

        line_dict = self._comp_line_dict()

        Ref1 = (line_dict["w3-w4"].get_begin() + line_dict["w1-w2"].get_begin()) / 2
        Ref2 = (line_dict["w3s-w4s"].get_begin() + line_dict["w1s-w2s"].get_begin()) / 2

        # Create the surfaces
        wind1_lines = [
            line_dict["w3-w4"],
            line_dict["w4-w1"],
            line_dict["w1-w2"],
            line_dict["w2-w3"],
        ]

        wind2_lines = [
            line_dict["w3s-w4s"],
            line_dict["w4s-w1s"],
            line_dict["w1s-w2s"],
            line_dict["w2s-w3s"],
        ]

        surf_list = list()
        surf_list.append(
            SurfLine(
                line_list=wind1_lines,
                label=f"{lam_label}_{WIND_LAB}_R0-T0-S0",
                point_ref=Ref1,
            )
        )
        surf_list.append(
            SurfLine(
                line_list=wind2_lines,
                label=f"{lam_label}_{WIND_LAB}_R0-T1-S0",
                point_ref=Ref2,
            )
        )

        # Rotate and translate the surfaces
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.SlotW62 import *


    def check(self):
        """Check that the SlotW62 object is correct

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        None
        Raises
        -------
        S62_InnerCheckError
            Slot 62 is for inner lamination only

        """
        if self.is_outwards():
            raise S62_InnerCheckError("Slot 62 is for inner lamination only")

        if self.H3 + self.H2 > self.H0:
            raise S62_WindHError("You must have H3+H2 < H0")

        if self.W0 == 0:
            raise S62_W0Error("You must have W0 > 0")

        if self.W1 == 0:
            raise S62_W1Error("You must have W1 > 0")

        if self.H1 == 0:
            raise S62_H1Error("You must have H1 > 0")

        if self.W2 == 0:
            raise S62_W2Error("You must have W2 > 0")

        if self.H2 == 0:
            raise S62_H2Error("You must have H2 > 0")
    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        slot_pitch = 2 * pi / self.Zs
        tooth_angle = 2 * arcsin(self.W1 / (2 * self.get_Rbo()))

        return slot_pitch - tooth_angle
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]

        return Rbo - abs(Z4)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        return abs(Zw1 - Zw2)
