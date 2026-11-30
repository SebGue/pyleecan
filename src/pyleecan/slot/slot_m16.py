    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotM16 import *


    def check(self):
        """Check that the SlotM16 object is correct

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        None

        Raises
        -------
        S29_W01CheckError
            You must have W0 < W1

        """
        if self.W1 <= self.W0:
            raise S16_W01CheckError("You must have W0 < W1")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM16
            A SlotM16 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
