    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import sqrt


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        point_dict = self._comp_point_coordinate()
        Zmid = point_dict["Zmid"]
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        Rbo = self.get_Rbo()

        if self.is_outwards():
            return np_abs(sqrt(Z2.real**2 + Z2.imag**2)) - np_abs(Rbo)

        else:
            return self.H0
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import sqrt


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """
        return self.comp_height()
    # -*- coding: utf-8 -*-
    from numpy import arcsin, pi, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        S1 = abs(Z1.real - Z2.real) * (self.W1 + self.W0) / 2

        if self.is_outwards():
            return S1 - Sarc
        else:
            return S1 + Sarc
    # -*- coding: utf-8 -*-
    from numpy import arcsin, pi, sin


    def comp_surface_active(self):
        """Compute the Slot active inner surface (by analytical computation)

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """
        return self.comp_surface()  # Magnet perfectly match the slot
