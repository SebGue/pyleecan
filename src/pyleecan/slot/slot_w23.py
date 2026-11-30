    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z6 = point_dict["Z6"]

        if self.is_outwards():
            return abs(Z4) - abs((Z3 + Z6) / 2)
        else:
            return abs(Z3) - abs(Z4)
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return self.comp_surface_active() + self.comp_surface_opening()
    # -*- coding: utf-8 -*-

    from numpy import arcsin, sin, sqrt


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """
        if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        # By Pythagore
        # self.H2 projection
        H2 = sqrt(self.H2**2 - ((self.W2 - self.W1) / 2.0) ** 2)
        S2 = 0.5 * (self.W1 + self.W2) * H2

        if self.is_outwards():
            Rslot = Rbo + self.comp_height()  # External radius of the slot
            alpha = float(2 * arcsin(self.W2 / (2 * Rslot)))  # W2 in rad
            S3 = (Rslot**2.0) / 2.0 * (alpha - sin(alpha))
            return S2 + S3
        else:
            Rslot = Rbo - self.comp_height()  # External radius of the slot
            alpha = float(2 * arcsin(self.W2 / (2 * Rslot)))  # W2 in rad
            S3 = (Rslot**2.0) / 2.0 * (alpha - sin(alpha))
            return S2 - S3
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """
        if self.is_cstt_tooth and (self.W1 is None or self.W2 is None):
            # Compute W1 and W2 to match W3 tooth constraint
            self._comp_W()

        Rbo = self.get_Rbo()

        # Wint is the with at the top of the opening
        alpha = self.comp_angle_opening()
        if self.is_outwards():
            Wint = 2 * sin(alpha / 2) * (Rbo + self.H0)
            # Arc between opening H0 and wedge H1
            Sarc = ((Rbo + self.H0) ** 2.0) / 2.0 * (alpha - sin(alpha))
            # The opening part is radial
            S1 = (pi * ((Rbo + self.H0) ** 2) - pi * (Rbo**2)) * alpha / (2 * pi) - Sarc
        else:
            Wint = 2 * sin(alpha / 2) * (Rbo - self.H0)
            # Arc between opening H0 and wedge H1
            Sarc = ((Rbo - self.H0) ** 2.0) / 2.0 * (alpha - sin(alpha))
            # The opening part is radial
            S1 = (pi * (Rbo**2) - pi * ((Rbo - self.H0) ** 2)) * alpha / (2 * pi) + Sarc

        S2 = 0.5 * self.get_H1() * (Wint + self.W1)

        return S1 + S2
