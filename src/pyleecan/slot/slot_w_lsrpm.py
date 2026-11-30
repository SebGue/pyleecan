    from numpy import arcsin, exp, pi, sqrt, sin, cos


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotWLSRPM：
            A SlotWLSRPM： object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()
        return 2 * (pi / self.Zs - arcsin(self.W3 / 2 / Rbo))
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H2
    def comp_height_damper(self):
        """Compute the height of the damper winding area

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object

        Returns
        -------
        Hwind: float
            Height of the damper winding area [m]

        """

        return self.H3
    def comp_height_wind(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2 - self.H3
