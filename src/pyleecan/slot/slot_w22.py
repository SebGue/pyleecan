    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """
        Rbo = self.get_Rbo()

        if self.is_outwards():
            # Surface of the external disk
            Sext = ((self.H2 + self.H0 + Rbo) ** 2) * pi

            # Surface of the internal disk
            Sint = ((self.H0 + Rbo) ** 2) * pi
        else:
            # Surface of the external disk
            Sext = ((Rbo - self.H0) ** 2) * pi

            # Surface of the internal disk
            Sint = ((Rbo - self.H2 - self.H0) ** 2) * pi

        # Surface of the ring
        Sring = Sext - Sint

        # Only an W2 angle of the ring
        return Sring * self.W2 / (2 * pi)
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """
        Rbo = self.get_Rbo()

        # Computation of isthmus surface
        if self.is_outwards():
            # Surface of the external disk
            Sext = ((self.H0 + Rbo) ** 2) * pi

            # Surface of the internal disk
            Sint = (Rbo**2) * pi
        else:
            # Surface of the external disk
            Sext = (Rbo**2) * pi

            # Surface of the internal disk
            Sint = ((Rbo - self.H0) ** 2) * pi
        # Surface of the ring
        Sring = Sext - Sint

        # Only an W0 angle of the ring
        return Sring * self.W0 / (2 * pi)
    from ....Functions.labels import WIND_LAB, DRAW_PROP_LAB
    from ....Classes.SurfLine import SurfLine


    def get_surface_active(self, alpha=0, delta=0):
        """Return the full winding surface

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_wind: Surface
            Surface corresponding to the Winding Area
        """

        # Create curve list
        line_dict = self._comp_line_dict()
        curve_list = [
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-2"],
        ]
        curve_list = [line for line in curve_list if line is not None]

        # Only the closing arc (7-2) needs to be drawn (in FEMM)
        for curve in curve_list[:-1]:
            if curve.prop_dict is None:
                curve.prop_dict = dict()
            curve.prop_dict.update({DRAW_PROP_LAB: False})

        # Create surface
        label = self.parent.get_label() + "_" + WIND_LAB + "_R0-T0-S0"
        if self.is_outwards():
            Zmid = self.get_Rbo() + self.H0 + self.H2 / 2
        else:
            Zmid = self.get_Rbo() - self.H0 - self.H2 / 2
        surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface
