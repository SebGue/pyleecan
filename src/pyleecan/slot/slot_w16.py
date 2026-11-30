    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return self.W0
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0 + self.H2
    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW16
            A SlotW16 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
