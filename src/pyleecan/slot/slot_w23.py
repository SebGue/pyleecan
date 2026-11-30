    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z6 = point_dict["Z6"]

        if self.is_outwards():
            return abs(Z4) - abs((Z3 + Z6) / 2)
        else:
            return abs(Z3) - abs(Z4)
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW23
            A SlotW23 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return self.comp_surface_active() + self.comp_surface_opening()
