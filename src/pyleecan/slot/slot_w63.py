    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Rext = self.get_Rbo()
        Rint = abs(Z5)

        # Surface of a slot pitch
        Sring = (pi * Rext**2 - pi * Rint**2) / self.Zs

        # Surface define by arc of circle between Z4 and Z5 with radius abs(Z5)
        # bottom is not a cercle
        D54 = abs(Z5 - Z4)
        alpha = 2 * arcsin(D54 / (2 * Rint))
        Sarc_bot2 = (Rint**2.0) / 2.0 * (alpha - sin(alpha))

        # Tooth surface
        H = sin(self.H1) * (self.W1 - self.W0) / 2
        St = (
            self.H0 * self.W0
            + self.H2 * self.W1
            + H * (self.W1 - self.W0) / 2
            + self.W0 * H
        )

        # Surface define by arc of circle between Z8 and Z1d with radius rbo
        alpha_top = 2 * arcsin(self.W1 / (2 * Rext))
        Sarc_top = (Rext**2.0) / 2.0 * (alpha_top - sin(alpha_top))

        # Surface define by arc of circle between Z5 and Z4d with radius abs(Z5)
        alpha_bot = 2 * arcsin(self.W0 / (2 * Rint))
        Sarc_bot1 = (Rint**2.0) / 2.0 * (alpha_bot - sin(alpha_bot))

        return Sring - (St + Sarc_top - Sarc_bot1) + Sarc_bot2
    # -*- coding: utf-8 -*-
    from numpy import arcsin, sin


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """
        Rbo = self.get_Rbo()
        surface = self.comp_surface()

        point_dict = self._comp_point_coordinate()
        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        s_bottom = abs(Zw1 - Zw2) * self.W2

        # top cercle
        D81 = abs(Z8 - Z1)
        alpha = 2 * arcsin(D81 / (2 * Rbo))
        Sarc_top = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        D72 = abs(Z7 - Z2)

        Striangle = (Z8.real - Z7.real) * (Z8.imag - Z7.imag)

        Srect = D72 * (Z8.real - Z7.real)

        return surface - s_bottom - Sarc_top - Striangle - Srect
