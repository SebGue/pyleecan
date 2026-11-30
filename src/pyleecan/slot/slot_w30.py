    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        point_dict = self._comp_point_coordinate()
        if self.R2 != 0:
            Z7 = point_dict["Z7"]
            Z6 = point_dict["Z6"]
        else:
            Z7 = point_dict["Z60"]
            Z6 = point_dict["Z80"]

        Rbo = self.get_Rbo()

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Harc = float(Rbo * (1 - cos(alpha / 2)))

        if self.is_outwards():
            return abs(Z7) - Rbo

        else:
            return abs((Z7 + Z6) / 2 - Rbo)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """
        return self.H1
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW30
            A SlotW30 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        # comp_surface_active is an numerical computation (defined in Slot class)
        # comp_surface_opening is an analytical computation
        return self.comp_surface_active() + self.comp_surface_opening()
