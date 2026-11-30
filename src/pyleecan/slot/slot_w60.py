    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def _comp_line_dict(self):
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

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
        Z9 = point_dict["Z9"]
        Z10 = point_dict["Z10"]
        Z11 = point_dict["Z11"]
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
        line_dict["1-2"] = Arc1(Z1, Z2, self.R1)
        line_dict["2-3"] = Segment(Z2, Z3)
        line_dict["3-4"] = Segment(Z3, Z4)
        line_dict["4-5"] = Segment(Z4, Z5)
        line_dict["5-6"] = Segment(Z5, Z6)
        line_dict["6-7"] = Segment(Z6, Z7)
        line_dict["7-8"] = Segment(Z7, Z8)
        line_dict["8-9"] = Segment(Z8, Z9)
        line_dict["9-10"] = Segment(Z9, Z10)
        line_dict["10-11"] = Arc1(Z10, Z11, self.R1)
        line_dict["11-1"] = Arc1(Z11, Z1, -self.get_Rbo(), is_trigo_direction=False)
        # Winding lines
        line_dict["w3-w4"] = Segment(Zw3, Zw4)
        line_dict["w4-w1"] = Segment(Zw4, Zw1)
        line_dict["w1-w2"] = Segment(Zw1, Zw2)
        line_dict["w2-w3"] = Segment(Zw2, Zw3)

        line_dict["w3s-w4s"] = Segment(Zw3s, Zw4s)
        line_dict["w4s-w1s"] = Segment(Zw4s, Zw1s)
        line_dict["w1s-w2s"] = Segment(Zw1s, Zw2s)
        line_dict["w2s-w3s"] = Segment(Zw2s, Zw3s)
        # For opening surface (first winding)
        line_dict["4-w1"] = Segment(Z4, Zw1)
        line_dict["w2-5"] = Segment(Zw2, Z5)
        line_dict["3-w4"] = Segment(Z3, Zw4)
        line_dict["w3-6"] = Segment(Zw3, Z6)
        line_dict["w1-w4"] = Segment(Zw1, Zw4)
        line_dict["w4-w3"] = Segment(Zw4, Zw3)
        line_dict["w3-w2"] = Segment(Zw3, Zw2)
        # For opening surface (first winding)
        line_dict["7-w2s"] = Segment(Z7, Zw2s)
        line_dict["w1s-8"] = Segment(Zw1s, Z8)
        line_dict["6-w3s"] = Segment(Z6, Zw3s)
        line_dict["w4s-9"] = Segment(Zw4s, Z9)
        return line_dict
    # -*- coding: utf-8 -*-
    from numpy import pi, exp, cos, arcsin


    def _comp_point_coordinate(self):
        """Compute the point coordinate needed to plot the Slot.

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates

        """

        Rbo = self.get_Rbo()
        hsp = pi / self.Zs

        # Zxt => In the tooth ref (Ox as the sym axis of the tooth)
        Z1t = Rbo

        # Height of the arc (Z2t, Rbo-R1, Z2t.conjugate())
        alpha = arcsin(self.W1 / (2 * self.R1))
        Harc = float(self.R1 * (1 - cos(alpha)))

        Z2t = Rbo - Harc + 1j * self.W1 / 2
        Z3t = Z2t - self.H1
        Z4t = Z3t.real + 1j * self.W2 / 2
        Z5t = Z4t - self.H2
        Z6t = (Z5t.real / cos(hsp)) * exp(1j * hsp)

        # Go to the slot ref
        Z1 = Z1t * exp(-1j * hsp)
        Z2 = Z2t * exp(-1j * hsp)
        Z3 = Z3t * exp(-1j * hsp)
        Z4 = Z4t * exp(-1j * hsp)
        Z5 = Z5t * exp(-1j * hsp)
        Z6 = Z6t * exp(-1j * hsp)
        Z7 = Z5.conjugate()
        Z8 = Z4.conjugate()
        Z9 = Z3.conjugate()
        Z10 = Z2.conjugate()
        Z11 = Z1.conjugate()

        # Compute the point in the tooth ref
        Z4t = Z4 * exp(1j * hsp)
        Z5t = Z5 * exp(1j * hsp)
        Zw1t = Z4t - self.H3
        Zw2t = Z5t + self.H4
        Zw3t = Zw2t + 1j * ((self.W1 - self.W2) / 2 - self.W3)
        Zw4t = Zw1t + 1j * ((self.W1 - self.W2) / 2 - self.W3)

        # Go back to slot ref
        Zw1 = Zw1t * exp(1j * -hsp)
        Zw2 = Zw2t * exp(1j * -hsp)
        Zw3 = Zw3t * exp(1j * -hsp)
        Zw4 = Zw4t * exp(1j * -hsp)
        Zw1s = Zw1.conjugate()
        Zw2s = Zw2.conjugate()
        Zw3s = Zw3.conjugate()
        Zw4s = Zw4.conjugate()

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
        point_dict["Z9"] = Z9
        point_dict["Z10"] = Z10
        point_dict["Z11"] = Z11
        point_dict["Zc"] = (Rbo - self.R1) * exp(1j * (pi / self.Zs))
        point_dict["Zw5"] = (Z3t - self.H2) * exp(-1j * hsp)
        point_dict["Zw5s"] = point_dict["Zw5"].conjugate()
        point_dict["Zw1"] = Zw1
        point_dict["Zw2"] = Zw2
        point_dict["Zw3"] = Zw3
        point_dict["Zw4"] = Zw4
        point_dict["Zw1s"] = Zw1s
        point_dict["Zw2s"] = Zw2s
        point_dict["Zw3s"] = Zw3s
        point_dict["Zw4s"] = Zw4s

        return point_dict
    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        curve_list: list
            A list of 8 Segment and 2 Arc1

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
            line_dict["8-9"],
            line_dict["9-10"],
            line_dict["10-11"],
        ]
        return [line for line in curve_list if line is not None]
    from ....Methods.Slot.Slot import SlotCheckError
    from numpy import pi, exp

    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Methods.Slot.SlotW60 import S60_WindError
    from ....Functions.labels import WIND_LAB


    def build_geometry_active(self, Nrad, Ntan, is_simplified=False, alpha=0, delta=0):
        """Split the slot winding area in several zone

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object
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

        Raises
        -------
        S60_WindError
            Slot 60 can use only for winding with Nrad=1 and Ntan=2

        """

        if Nrad != 1 or Ntan != 2:
            raise S60_WindError("Slot 60 can use only for winding with Nrad=1 and Ntan=2")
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
                label=lam_label + "_" + WIND_LAB + "_R0-T0-S0",
                point_ref=Ref1,
            )
        )
        surf_list.append(
            SurfLine(
                line_list=wind2_lines,
                label=lam_label + "_" + WIND_LAB + "_R0-T1-S0",
                point_ref=Ref2,
            )
        )

        # Rotate and translate the surfaces
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW60 import *


    def check(self):
        """Check that the SlotW60 object is correct

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        None

        Raises
        -------
        S60_InnerCheckError
           Slot 60 is for inner lamination only
        S60_W21CheckError
            You must have W2 < W1
        S60_RCheckError
            You must have R1 <= Rbo
        S60_WindHError
            You must have W3+W4 < H2
        S60_WindWError
            You must have W3 < (W1-W2)/2

        """

        if self.is_outwards():
            raise S60_InnerCheckError("Slot 60 is for inner lamination only")

        if self.W1 <= self.W2:
            raise S60_W21CheckError("You must have W2 < W1")

        if self.R1 > self.get_Rbo():
            raise S60_RCheckError("You must have R1 <= Rbo")

        if self.H3 + self.H4 >= self.H2:
            raise S60_WindHError("You must have W3+W4 < H2")

        if self.W3 >= (self.W1 - self.W2) / 2:
            raise S60_WindWError("You must have W3 < (W1-W2)/2")
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return 2 * pi / self.Zs
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]

        return Rbo - abs(Z5)
    # -*- coding: utf-8 -*-

    from numpy import pi, exp


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]

        # Compute the point in the tooth ref
        hsp = pi / self.Zs
        Z4t = Z4 * exp(1j * hsp)
        Zw4t = Z4t - self.H3 + 1j * ((self.W1 - self.W2) / 2 - self.W3)

        return abs(Zw4t) - abs(Z5)
