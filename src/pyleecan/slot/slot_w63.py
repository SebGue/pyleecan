    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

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

        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        Zw1s = point_dict["Zw1s"]
        Zw2s = point_dict["Zw2s"]

        # Creation of curve
        line_dict = dict()
        line_dict["1-2"] = Segment(Z1, Z2)
        line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Segment(Z4, Z5)
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)

        # Winding lines
        line_dict["w1-2"] = Segment(Zw1, Z2)
        line_dict["2-w1"] = Segment(Z2, Zw1)
        line_dict["4-w2"] = Segment(Z4, Zw2)
        line_dict["w2-w1"] = Segment(Zw2, Zw1)
        line_dict["w1-w2"] = Segment(Zw1, Zw2)

        line_dict["w2s-5"] = Segment(Zw2s, Z5)
        line_dict["7-w1s"] = Segment(Z7, Zw1s)
        line_dict["w1s-w2s"] = Segment(Zw1s, Zw2s)

        line_dict["w1s-7"] = Segment(Zw1s, Z7)

        line_dict["w2s-w1s"] = Segment(Zw2s, Zw1s)
        line_dict["w2-w2s"] = Segment(Zw2, Zw2s)

        line_dict["7-2"] = Segment(Z7, Z2)
        line_dict["2-7"] = Segment(Z2, Z7)

        line_dict["8-1"] = Arc1(Z8, Z1, -abs(Z8), is_trigo_direction=False)

        if self.H2 == 0:
            line_dict["7w-2w"] = Arc1(Z7, Z2, -abs(Z7), is_trigo_direction=False)

        return line_dict
    # -*- coding: utf-8 -*-
    from numpy import pi, exp, arcsin, sin
    from ....Functions.Geometry.inter_line_line import inter_line_line


    def _comp_point_coordinate(self):
        """Compute the point coordinate needed to plot the Slot.

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates

        """

        Rbo = self.get_Rbo()
        hsp = pi / self.Zs  # Half slot pitch

        alpha = arcsin(self.W1 / (2 * Rbo))

        # Point used to define geometry of slot
        Z1 = Rbo * exp(1j * alpha)
        Z2 = Z1 - self.H2
        Z3 = Z2 - ((self.W1 - self.W0) / 2) * sin(self.H1) - 1j * ((self.W1 - self.W0) / 2)
        Z4 = Z3 - self.H0

        # Set points in correct base with a rotation
        Z1 = Z1 * exp(-1j * hsp)
        Z2 = Z2 * exp(-1j * hsp)
        Z3 = Z3 * exp(-1j * hsp)
        Z4 = Z4 * exp(-1j * hsp)

        Z5 = Z4.conjugate()
        Z6 = Z3.conjugate()
        Z7 = Z2.conjugate()
        Z8 = Z1.conjugate()

        Zmid = (Z2 + Z7) / 2

        # Zw are points used to define geometry of winding
        Zw1 = Zmid - 1j * self.W2 / 2
        Zc = Zw1 - 1
        Zw2 = inter_line_line(Z5, Z4, Zw1, Zc)
        Zw2 = Zw2[0]

        Zw1s = Zw1.conjugate()
        Zw2s = Zw2.conjugate()

        point_dict = dict()
        # symetry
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
        point_dict["Zw1s"] = Zw1s
        point_dict["Zw2s"] = Zw2s

        return point_dict
    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        curve_list: list
            A list of 7 Segment

        """

        line_dict = self._comp_line_dict()

        if self.H2 != 0:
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

        else:
            # Creation of curve
            curve_list = [
                line_dict["2-3"],
                line_dict["3-4"],
                line_dict["4-5"],
                line_dict["5-6"],
                line_dict["6-7"],
            ]

        return [line for line in curve_list if line is not None]
    from ....Classes.SurfLine import SurfLine
    from ....Methods.Slot.SlotW63 import S63_WindError
    from ....Functions.labels import WIND_LAB


    def build_geometry_active(self, Nrad, Ntan, is_simplified=False, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object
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
            raise S63_WindError("Slot 63 can use only for winding with Nrad=1 and Ntan=2")
        self.check()

        # get the name of the lamination
        lam_label = self.parent.get_label()

        line_dict = self._comp_line_dict()

        if self.W2 != 0:
            Ref1 = (line_dict["w1-2"].get_begin() + line_dict["4-w2"].get_begin()) / 2
            Ref2 = (line_dict["w1s-w2s"].get_begin() + line_dict["5-6"].get_begin()) / 2

            # Create the surfaces
            wind1_lines = [
                line_dict["w1-2"],
                line_dict["2-3"],
                line_dict["3-4"],
                line_dict["4-w2"],
                line_dict["w2-w1"],
            ]

            wind2_lines = [
                line_dict["w1s-w2s"],
                line_dict["w2s-5"],
                line_dict["5-6"],
                line_dict["6-7"],
                line_dict["7-w1s"],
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

        else:
            Ref1 = (line_dict["7-2"].get_begin() + line_dict["4-5"].get_begin()) / 2

            # Create the surfaces
            wind1_lines = [
                line_dict["7-2"],
                line_dict["2-3"],
                line_dict["3-4"],
                line_dict["4-5"],
                line_dict["5-6"],
                line_dict["6-7"],
            ]

            surf_list = list()
            surf_list.append(
                SurfLine(
                    line_list=wind1_lines,
                    label=f"{lam_label}_{WIND_LAB}_R0-T0-S0",
                    point_ref=Ref1,
                )
            )

        # Rotate and translate the surfaces
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.SlotW63 import *


    def check(self):
        """Check that the SlotW63 object is correct

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        None
        Raises
        -------
        S63_InnerCheckError
            Slot 63 is for inner lamination only

        """
        if self.is_outwards():
            raise S63_InnerCheckError("Slot 63 is for inner lamination only")

        if self.W0 >= self.W1:
            raise S63_W0CheckError("You must have W1 > W0")

        if self.H0 == 0:
            raise S63_H0CheckError("You must have H0 > 0")

        if self.W0 == 0:
            raise S63_W0CheckError("You must have W0 > 0")
    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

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
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]
        Z4 = point_dict["Z4"]

        return Rbo - abs((Z5 + Z4) / 2)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        return abs(Zw1 - Zw2)
