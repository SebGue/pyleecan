    def comp_width_wire(self):
        """Return wire diameter

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        W: float
            Wire diameter [m]

        """

        return self.Wwire
    def is_round_wire(self):
        """Return if wire is round

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        is_round_wire: bool
            is_round_wire is always False since wire is rectangular

        """

        return True
