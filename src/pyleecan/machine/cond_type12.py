    from numpy import sqrt


    def comp_nb_radial_wire(self):
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Nwppc_rad: int
            Number of adjacent wires in radial direction

        """

        return int(sqrt(self.Nwppc))
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface(self):
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        return pi * ((self.comp_width() / 2.0) ** 2)
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface_active(self):
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = ((self.Wwire / 2.0) ** 2) * pi * self.Nwppc

        return Sact
    # -*- coding: utf-8 -*-


    def comp_width(self):
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        W: float
            Width of the conductor [m]

        """

        if self.Wins_cond is None:
            if self.Nwppc == 1:
                Wins_wire = self.Wins_wire if self.Wins_wire is not None else 0
                width = self.Wwire + 2 * Wins_wire
            else:
                raise Exception("Conductor diameter not set")
        else:
            width = self.Wins_cond

        return width
