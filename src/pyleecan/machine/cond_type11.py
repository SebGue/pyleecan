    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        H: float
            Height of the conductor [m]

        """

        return (2 * self.Wins_wire + self.Hwire) * self.Nwppc_rad
    def comp_height_wire(self):
        """Return wire height

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        H: float
            Height of the wire [m]

        """

        return self.Hwire
    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in circumferential direction

        """

        return self.Nwppc_tan
    def comp_nb_radial_wire(self):
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in radial direction

        """

        return self.Nwppc_rad
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType11
            A CondType11 object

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
        self : CondType11
            A CondType11 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = self.Hwire * self.Wwire * self.Nwppc_tan * self.Nwppc_rad

        return Sact
    # -*- coding: utf-8 -*-


    def comp_width(self):
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        W: float
            Width of the conductor [m]

        """

        return (2 * self.Wins_wire + self.Wwire) * self.Nwppc_tan
    def comp_width_wire(self):
        """Return wire width

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        W: float
            Width of the wire [m]

        """

        return self.Wwire
