    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW61
            A SlotW61 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]
        Rext = self.get_Rbo()
        Rint = abs(Z5)

        # Surface of a slot pitch
        Sring = (pi * Rext**2 - pi * Rint**2) * 1 / self.Zs

        # Tooth surface
        St = self.H1 * self.W1 + self.H2 * self.W2 + self.H0 * (self.W0 + self.W1) / 2

        alpha_top = 2 * arcsin(self.W0 / (2 * Rext))
        Sarc_top = (Rext**2.0) / 2.0 * (alpha_top - sin(alpha_top))

        alpha_bot = 2 * arcsin(self.W2 / (2 * Rint))
        Sarc_bot = (Rint**2.0) / 2.0 * (alpha_bot - sin(alpha_bot))

        return Sring - (St + Sarc_top - Sarc_bot)
    # -*- coding: utf-8 -*-


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding

        Parameters
        ----------
        self : SlotW61
            A SlotW61 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        return 2 * (self.H2 - self.H3 - self.H4) * ((self.W1 - self.W2) / 2 - self.W3)
    def get_surface_active(self, alpha=0, delta=0):
        """Return the full winding surface

        Parameters
        ----------
        self : SlotW61
            A SlotW61 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_wind: Surface
            Surface corresponding to the Winding Area
        """

        raise Exception("get_surface_active not available for SlotW61")
    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import SOP_LAB, DRAW_PROP_LAB


    def get_surface_opening(self, alpha=0, delta=0):
        """Return the list of surfaces defining the opening area of the Slot

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_list : list
            list of surfaces objects
        """

        # Create curve list
        line_dict = self._comp_line_dict()
        curve_list = [
            line_dict["1-2"],
            line_dict["2-3"],
        ]
        if self.H3 > 0:
            curve_list.extend([line_dict["3-4"], line_dict["4-w1"], line_dict["w1-w4"]])
        elif self.W3 > 0:
            curve_list.append(line_dict["3-w4"])
        curve_list.append(line_dict["w4-w3"])
        if self.H4 > 0:
            curve_list.extend([line_dict["w3-w2"], line_dict["w2-5"]])
        else:
            curve_list.append(line_dict["w3-5"])

        curve_list.append(line_dict["5-6"])
        #  second winding
        if self.H4 > 0:
            curve_list.extend([line_dict["6-w2s"], line_dict["w2s-w3s"]])
        else:
            curve_list.append(line_dict["6-w3s"])
        curve_list.append(line_dict["w3s-w4s"])
        if self.H3 > 0:
            curve_list.extend([line_dict["w4s-w1s"], line_dict["w1s-7"], line_dict["7-8"]])
        elif self.W3 > 0:
            curve_list.append(line_dict["w4s-8"])
        curve_list.extend([line_dict["8-9"], line_dict["9-10"], line_dict["10-1"]])

        curve_list = [line for line in curve_list if line is not None]

        # Only the closing arc (10-1) needs to be drawn (in FEMM)
        for curve in curve_list[:-1]:
            if curve.prop_dict is None:
                curve.prop_dict = dict()
            curve.prop_dict.update({DRAW_PROP_LAB: False})

        # Create surface
        Z9 = line_dict["9-10"].get_begin()
        Z2 = line_dict["1-2"].get_end()
        Zmid = (Z9 + Z2) / 2
        label = self.parent.get_label() + "_" + SOP_LAB + "_R0-T0-S0"
        surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

        # Apply transformation
        if alpha != 0:
            surface.rotate(alpha)
        if delta != 0:
            surface.translate(delta)

        return [surface]
