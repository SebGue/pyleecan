    from numpy import sqrt


    def comp_height_wire(self):
        """Return wire height

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        H: float
            Height of the bar [m]

        """

        if self.parent is not None and self.parent.parent is not None:
            Hbar = self.parent.parent.slot.comp_height()

        else:
            Hbar = sqrt(self.Sbar)

        return Hbar
    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in circumferential direction

        """

        return 1
    def comp_nb_radial_wire(self):
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in radial direction

        """

        return 1
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType22
            A CondType22 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        return self.Sbar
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
