    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.Slot19 import *


    def check(self):
        """Check that the Slot19 object is correct

        Parameters
        ----------
        self : Slot19
            A Slot19 object

        Returns
        -------
        None

        Raises
        -------
        S19_H2CheckError
            H1 must be > 0

        S19_W1CheckError
            W1 must be > 0
        """
        if self.W1 < 0:
            raise S19_W1CheckError("W1 must be larger than zero")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_bottom(self):
        """Compute the slot bottom angle of the Slot

        Parameters
        ----------
        self : Slot19
            A Slot19 object

        Returns
        -------
        alpha: float
            slot bottom angle [rad]

        """

        Rbo = self.get_Rbo()

        if self.Wx_is_rad:
            return self.W1
        else:
            if self.is_outwards():
                alpha = 2 * float(arcsin(self.W1 / (2 * Rbo + 2 * self.H0)))
            else:  # inward slot
                alpha = 2 * float(arcsin(self.W1 / (2 * Rbo - 2 * self.H0)))

        return alpha
