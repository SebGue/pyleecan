    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW29 import *


    def check(self):
        """Check that the SlotW29 object is correct

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        None

        Raises
        -------
        S29_W01CheckError
            You must have W0 <= W1

        S29_W12CheckError
            You must have W1 <= W2

        S29_H2CheckError
            You must have H2 > 0

        """
        if self.W1 < self.W0:
            raise S29_W01CheckError("You must have W0 <= W1")

        elif self.H2 == 0:
            raise S29_H2CheckError("You must have H2 > 0")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo()

        # Computation of the arc height
        alpha = self.comp_angle_opening() / 2
        Harc = float(Rbo * (1 - cos(alpha)))

        if self.is_outwards():
            return abs(Rbo - Harc + self.H0 + self.H1 + self.H2 + 1j * self.W2 / 2.0) - Rbo
        else:
            return self.H0 + self.H1 + self.H2 + Harc
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW29
            A SlotW29 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
