    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation for comp_surface_opening and numerical computation for comp_surface_active).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
    from numpy import sin


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """
        if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        S1 = self.H0 * self.W0
        H1 = self.get_H1()

        S2 = 0.5 * (self.W0 + self.W1) * H1

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        # Because Slamination = S - Zs * Sslot
        if self.is_outwards():
            return S1 + S2 - Sarc
        else:
            return S1 + S2 + Sarc
    # -*- coding: utf-8 -*-

    from numpy import arcsin, exp, pi, tan
    from ....Functions.Geometry.inter_line_line import inter_line_line


    def get_H1(self):
        """Return H1 in [m]

        Parameters
        ----------
        self : SlotW11_2
            A SlotW11_2 object

        Returns
        -------
        H1: float
            H1 in [m]

        """

        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))

        if self.is_outwards():
            Z2 = (Rbo + self.H0) * exp(-1j * alpha)

        else:  # inward slot
            Z2 = (Rbo - self.H0) * exp(-1j * alpha)

        if self.H1_is_rad:  # H1 in rad
            if self.is_cstt_tooth:
                Z2t = Z2 * exp(1j * pi / self.Zs)
                Zangle = exp(-1j * ((pi / 2) - self.H1)) + Z2t

                Zt1 = 1j * (self.W3 / 2)
                Zt2 = 1 + (1j * self.W3) / 2
                L = inter_line_line(Zt1, Zt2, Z2t, Zangle)
                Z3 = L[0]
                return abs(Z3.real - Z2.real)

            else:
                return (self.W1 - self.W0) * tan(self.H1) / 2.0  # convertion to m

        else:  # H1 in m
            return self.H1
