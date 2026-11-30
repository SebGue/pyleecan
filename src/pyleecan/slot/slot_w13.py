    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW13
            A SlotW13 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
    # -*- coding: utf-8 -*-


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotW13
            A SlotW13 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        return 0.5 * (self.W2 + self.W3) * self.H2
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW13
            A SlotW13 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """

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

    from numpy import tan


    def get_H1(self):
        """Return H1 in [m]

        Parameters
        ----------
        self : SlotW13
            A SlotW13 object

        Returns
        -------
        H1: float
            H1 in [m]

        """

        if self.H1_is_rad:  # H1 in rad
            return ((self.W1 - self.W0) / 2.0) * tan(self.H1)  # convertion to m
        else:  # H1 in m
            return self.H1
