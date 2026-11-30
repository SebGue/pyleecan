    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]

        if self.is_outwards():
            return abs(Z5) - Rbo
        else:
            return Rbo - abs(Z4)
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos, exp, pi, sin, tan


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """
        H1 = self.get_H1()
        Rbo = self.get_Rbo()

        # alpha is the angle to rotate P0 so ||P1,P10|| = W0
        alpha = arcsin(self.W0 / (2 * Rbo))

        # Compute W1 to have tooth width at W3
        Harc = Rbo * (1 - cos(alpha / 2))

        if self.is_outwards():
            R1 = Rbo - Harc + self.H0 + H1
        else:
            R1 = Rbo + Harc - self.H0 - H1

        theta1 = arcsin(self.W3 * 0.5 / R1) * 2
        hsp = pi / self.Zs
        W1 = sin((hsp * 2 - theta1) * 0.5) * R1 * 2

        Z9 = Rbo * exp(-1j * alpha)

        if self.is_outwards():
            Z8 = Z9 + self.H0
            Z7 = Z8 + H1 - (W1 - self.W0) * 1j / 2
        else:
            Z8 = Z9 - self.H0
            Z7 = Z8 - H1 - (W1 - self.W0) * 1j / 2

        # Rotate Z7 to get the tooth parallel to Ox
        Z7r = Z7 * exp(1j * hsp)
        if self.is_outwards():
            Z6r = Z7r + self.H3
        else:
            Z6r = Z7r - self.H3

        W2 = tan(hsp) * Z6r.real
        Z5r = Z6r.real + 1j * W2
        Z5 = Z5r * exp(-1j * hsp)
        Z3 = Z7.conjugate()

        Ztan1 = (Z3 + Z7) / 2.0
        Ztan2 = Z5

        return abs(Ztan1 - Ztan2)
    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        if self.wedge_type == 1:
            return (
                self.comp_surface_active()
                + self.comp_surface_opening()
                + self.comp_surface_wedge()
            )

        return self.comp_surface_active() + self.comp_surface_opening()
