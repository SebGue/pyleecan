    # -*- coding: utf-8 -*-


    def comp_surface_active(self):
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        return self.Sbar
    from numpy import sqrt


    def comp_width_wire(self):
        """Return bar width

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        W: float
            Width of the bar [m]

        """

        if self.parent is not None and self.parent.parent is not None:
            Wbar = self.parent.parent.slot.comp_width()

        else:
            Wbar = sqrt(self.Sbar)

        return Wbar
    def is_round_wire(self):
        """Return if wire is round

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        is_round_wire: bool
            is_round_wire is always False since bar shape is unknown

        """

        return False
