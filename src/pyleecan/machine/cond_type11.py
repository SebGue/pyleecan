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
