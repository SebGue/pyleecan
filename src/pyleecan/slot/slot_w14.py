    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]

        # Compute area of triangle Z5,Z6
        S1 = abs(Z6.imag) * abs(Z5.real - Z4.real) / 2
        S2 = (abs(Z6.imag) + abs(Z7.imag)) * abs(Z7.real - Z6.real) / 2

        if self.is_outwards():
            return (S1 + S2) * 2
        else:
            return (S2 - S1) * 2
    # -*- coding: utf-8 -*-

    from numpy import arcsin, cos, pi, sin


    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW14
            A SlotW14 object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """
        H1 = self.get_H1()
        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z7 = point_dict["Z7"]
        W1 = abs(Z7.imag) * 2

        S1 = (W1 + self.W0) * H1 / 2
        S0 = self.W0 * self.H0

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        # Selection type Wedge
        if self.wedge_type == 0:
            if self.is_outwards():
                return S1 + S0 - Sarc
            else:
                return S1 + S0 + Sarc

        if self.wedge_type == 1:
            if self.is_outwards():
                return S0 - Sarc
            else:
                return S0 + Sarc
