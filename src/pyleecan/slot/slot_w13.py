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
