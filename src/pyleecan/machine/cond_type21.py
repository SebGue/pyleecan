    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType21
            A CondType21 object

        Returns
        -------
        H: float
            Height of the conductor (with insulation) [m]

        """

        return self.Hbar + 2 * self.Wins
    def comp_height_wire(self):
        """Return bar height

        Parameters
        ----------
        self : CondType21
            A CondType21 object

        Returns
        -------
        H: float
            Height of the bar [m]

        """

        return self.Hbar
    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType21
            A CondType21 object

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
        self : CondType21
            A CondType21 object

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
        self : CondType21
            A CondType21 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        S = self.comp_height() * self.comp_width()

        return S
    # -*- coding: utf-8 -*-


    def comp_surface_active(self):
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType21
            A CondType21 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = self.Hbar * self.Wbar

        return Sact
    # -*- coding: utf-8 -*-


    def comp_width(self):
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType21
            A CondType21 object

        Returns
        -------
        W: float
            Width of the conductor (with insulation) [m]

        """

        return self.Wbar + 2 * self.Wins
    def comp_width_wire(self):
        """Return bar width

        Parameters
        ----------
        self : CondType21
            A CondType21 object

        Returns
        -------
        W: float
            Width of the bar [m]

        """

        return self.Wbar
