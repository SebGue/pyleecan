    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]
        if self.is_outwards():
            Ztan2 = Z5 + Z5.imag * (1 - 1j)
            return Ztan2.real - Rbo
        else:
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
            return Rbo - Ztan2.real
    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z2 = point_dict["Z2"]
        Z5 = point_dict["Z5"]
        Z7 = point_dict["Z7"]
        if self.is_outwards():
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
        else:
            Ztan2 = Z5 + Z5.imag * (+1 - 1j)
        Ztan1 = (Z2 + Z7) / 2.0

        return abs(Ztan2 - Ztan1)
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active() + self.comp_surface_opening()
