    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the top of the Slot is an Arc

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        H = self.R3 + self.H3 + self.H2 + self.H1

        # Computation of the arc height
        Rbo = self.get_Rbo()
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        if self.is_outwards():
            return H - Harc
        else:
            return H + Harc
    from numpy import sqrt


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotDC
            A SlotDC object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.R3 + self.H3 + self.H2 + sqrt((self.D1 / 2) ** 2 - (self.W1 / 2) ** 2)
