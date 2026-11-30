    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        return self.H1
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        R1 = abs(Z1)
        R2 = abs(Z2)

        S1 = pi * R1**2 * (self.W0 / (2 * pi))
        S2 = pi * R2**2 * (self.W0 / (2 * pi))

        return abs(S1 - S2)
    # -*- coding: utf-8 -*-
    from numpy import arcsin, sin


    def comp_surface_active(self):
        """Compute the Slot active inner surface (by analytical computation)

        Parameters
        ----------
        self : SlotM15
            A SlotM15 object

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """

        # "Main rectangle"
        point_dict = self._comp_point_coordinate()
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]
        S1 = abs(ZM1 - ZM2) * self.W1

        # Top Arc
        alpha = 2 * float(arcsin(self.W1 / (2 * self.Rtopm)))
        Sarc = (self.Rtopm**2.0) / 2.0 * (alpha - sin(alpha))

        # Bottom polar to remove
        alpha = 2 * float(arcsin(self.W1 / (2 * abs(ZM1))))
        Sarc2 = (abs(ZM1) ** 2.0) / 2.0 * (alpha - sin(alpha))

        return S1 + Sarc - Sarc2
