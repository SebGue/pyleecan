    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM12
            A SlotM12 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        Rbo = self.get_Rbo()

        if self.is_outwards():
            return abs(Z2) - Rbo
        else:
            return Rbo - abs((Z2 + Z3) / 2)
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM12
            A SlotM12 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        point_dict = self._comp_point_coordinate()
        ZM0 = point_dict["ZM0"]
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]
        ZM3 = point_dict["ZM3"]
        ZM4 = point_dict["ZM4"]

        if self.is_outwards():
            R1 = np_abs(ZM0)
            R2 = np_abs(ZM1)
        else:
            R1 = np_abs((ZM1 + ZM4) / 2)
            R2 = np_abs(ZM0)
        return R2 - R1
    # -*- coding: utf-8 -*-

    from numpy import sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM12
            A SlotM12 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        Rbo = self.get_Rbo()

        S1 = self.H0 * self.W0

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        # Because Slamination = S - Zs * Sslot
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
        self : SlotM12
            A SlotM12 object

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        ZM0 = point_dict["ZM0"]
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]
        alpha = 2 * float(arcsin(self.W1 / (2 * abs(ZM0))))
        Sarc = (abs(ZM0) ** 2.0) / 2.0 * (alpha - sin(alpha))

        S1 = abs(ZM1 - ZM2) * self.W1
        if self.is_outwards():
            return S1 - Sarc
        else:
            return S1 + Sarc
