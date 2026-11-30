    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        # Computation of the arc height (P1,0,P8)
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        # Height of the arc (P2,C1,P7)
        Hwind = self.comp_height_active()

        if self.is_outwards():
            return self.H0 + Hwind - Harc
        else:
            return self.H0 + Hwind + Harc
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        # Height of the arc (P2,C1,P7)
        alpha2 = arcsin(self.W0 / (2.0 * self.R1))
        Harc2 = float(self.R1 * (1 - cos(alpha2)))

        return self.H1 + self.R2 + self.R1 - Harc2
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW26
            A SlotW26 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
