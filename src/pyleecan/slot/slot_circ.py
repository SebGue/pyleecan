    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return self.comp_surface_active()
    # -*- coding: utf-8 -*-

    from numpy import pi, sin, arcsin


    def comp_surface_active(self):
        """Compute the Slot inner surface for winding (by analytical computation)

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        Swind: float
            Slot inner surface for winding [m**2]
        """

        R0 = self._comp_R0()
        alpha = float(2 * arcsin(self.W0 / (2 * R0)))
        # Area of the full circle
        S1 = pi * (R0**2)
        # Area of the top Arc
        S2 = (R0**2.0) / 2.0 * (alpha - sin(alpha))
        # Arc of the bore
        alpha_op = self.comp_angle_opening()
        S3 = (self.get_Rbo() ** 2.0) / 2.0 * (alpha_op - sin(alpha_op))

        if self.H0 < self.W0 / 2:
            # Center is in airgap
            if self.is_outwards():
                return S2 - S3
            else:
                return S2 + S3
        else:  # Center is in the Lamination
            if self.is_outwards():
                return S1 - S2 - S3
            else:
                return S1 - S2 + S3
    def comp_surface_opening(self):
        """Compute the Slot opening surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """

        return 0
    def convert_to_H0_bore(self):
        """Convert the slot to the other definition of H0

        Parameters:
        -----------
        self : SlotCirc
            A SlotCirc objec with is_H0_bore==False
        """

        if self.is_H0_bore:
            raise Exception("Error, slot is already H0 bore type!")

        self.H0 = self.comp_height()
        self.is_H0_bore = True
