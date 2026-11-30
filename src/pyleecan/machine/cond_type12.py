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
