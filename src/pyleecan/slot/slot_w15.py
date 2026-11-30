    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW15
            A SlotW15 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """
        return self.H1 + self.H2
    # -*- coding: utf-8 -*-

    from numpy import cos, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW15
            A SlotW15 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
