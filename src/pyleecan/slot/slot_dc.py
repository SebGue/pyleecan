    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the top of the Slot is an Arc

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        H = self.R3 + self.H3 + self.H2 + self.H1

        # Computation of the arc height
        Rbo = self.get_Rbo()
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        if self.is_outwards():
            return H - Harc
        else:
            return H + Harc
    from numpy import sqrt


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.R3 + self.H3 + self.H2 + sqrt((self.D1 / 2) ** 2 - (self.W1 / 2) ** 2)
    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the top of the Slot is an Arc

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        [
            Z1,
            Z2,
            Z3,
            Z4,
            Z5,
            Z6,
            Z7,
            Z8,
            Z9,
            Z10,
            Z11,
            Z12,
            _,
            _,
            _,
        ] = self._comp_point_coordinate()

        Rbo = self.get_Rbo()

        Swind = self.comp_surface_active()
        # Rectangle Z12,Z11,Z2,Z1
        S6 = self.W1 * abs(Z12.real - Z11.real)
        # Top arc of the slot (on bore radius)
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        if self.is_outwards():
            return Swind + S6 - Sarc
        else:
            return Swind + S6 + Sarc
    # -*- coding: utf-8 -*-

    from numpy import pi, sin, arcsin, abs as np_abs


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        [
            Z1,
            Z2,
            Z3,
            Z4,
            Z5,
            Z6,
            Z7,
            Z8,
            Z9,
            Z10,
            Z11,
            Z12,
            _,
            _,
            _,
        ] = self._comp_point_coordinate()

        # Half circle R3
        S1 = self.R3**2 * pi / 2
        # Tapeze H3
        S2 = self.H3 * (self.R3 * 2 + self.D2) / 2
        # Half circle D2
        S3 = (self.D2 / 2) ** 2 * pi / 2
        # Remove arc from Half Circle D2
        alpha1 = float(2 * arcsin(self.W2 / (2 * self.D2 / 2)))
        Sarc1 = ((self.D2 / 2) ** 2.0) / 2.0 * (alpha1 - sin(alpha1))
        # Rectangle Z10,Z9,Z4,Z3
        S4 = self.W2 * np_abs(Z10.real - Z9.real)
        # Circle D1
        S5 = (self.D1 / 2) ** 2 * pi
        # Remove arc from Circle D1 from rectangle Z10,Z9,Z4,Z3
        alpha2 = float(2 * arcsin(self.W2 / (2 * self.D1 / 2)))
        Sarc2 = ((self.D1 / 2) ** 2.0) / 2.0 * (alpha2 - sin(alpha2))
        # Remove arc from Circle D1 from W1 rectangle
        alpha3 = float(2 * arcsin(self.W1 / (2 * self.D1 / 2)))
        Sarc3 = ((self.D1 / 2) ** 2.0) / 2.0 * (alpha3 - sin(alpha3))

        return S1 + S2 + S3 - Sarc1 + S4 + S5 - Sarc2 - Sarc3
