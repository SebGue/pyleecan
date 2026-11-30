    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW61 import *


    def check(self):
        """Check that the SlotW61 object is correct

        Parameters
        ----------
        self : SlotW61
            A SlotW61 object

        Returns
        -------
        None
        Raises
        -------
        S61_InnerCheckError
           Slot 61 is for inner lamination only
        S61_W21CheckError
            You must have W2 < W1
        S61_WindHError
            You must have W3+W4 < H2
        S61_WindWError
            You must have W3 < (W1-W2)/2
        """

        if self.is_outwards():
            raise S61_InnerCheckError("Slot 61 is for inner lamination only")

        if self.W1 <= self.W2:
            raise S61_W21CheckError("You must have W2 < W1")

        if self.H3 + self.H4 >= self.H2:
            raise S61_WindHError("You must have W3+W4 < H2")

        if self.W3 >= (self.W1 - self.W2) / 2:
            raise S61_WindWError("You must have W3 < (W1-W2)/2")
    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW61
            A SlotW61 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        slot_pitch = 2 * pi / self.Zs
        tooth_angle = float(2 * arcsin(self.W0 / (2 * self.get_Rbo())))

        return slot_pitch - tooth_angle
