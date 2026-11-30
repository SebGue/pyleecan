    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]
        """

        return self.H0_bore + self.H0_gap
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return 0
