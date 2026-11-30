    def comp_height(self):
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        H: float
            Height of the conductor [m]

        """

        return (2 * self.Wins_wire + self.Wwire) * self.Nwppc_rad
    def comp_height_wire(self):
        """Return wire diameter

        Parameters
        ----------
        self : CondType13
            A CondType13 object

        Returns
        -------
        H: float
            Diameter of the wire [m]

        """

        return self.Wwire
    def comp_nb_circumferential_wire(self):
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType13
            A CondType13 object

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
        self : CondType13
            A CondType13 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in radial direction

        """

        return self.Nwppc_rad
