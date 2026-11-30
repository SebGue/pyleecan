    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW25 import *


    def check(self):
        """Check that the SlotW25 object is correct

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        None

        Raises
        -------
        S25_W4CheckError
            The teeth are too wide, reduce Zs or W4
        S25_HWCheckError
            The teeth are too wide, reduce Zs, H2 or W3

        """
        Rbo = self.get_Rbo()

        if self.H1 == 0:
            raise S25_W4CheckError("You must have H1>0 (use Slot 24 for H1=0)")
        if self.H2 == 0:
            raise S25_W4CheckError("You must have H2>0 (use Slot 24 for H2=0)")
        if self.W4 == self.W3:
            raise S25_W4CheckError("You must have W4 != W3 (use Slot 24 for W4=W3)")

        if 2 * arcsin(self.W4 / (2 * Rbo)) > 2 * pi / self.Zs:
            raise S25_W4CheckError("The teeth are too wide, reduce Zs or W4")

        if (
            not self.is_outwards()
            and 2 * arcsin(self.W3 / (2 * Rbo - self.H2 - self.H1)) > 2 * pi / self.Zs
        ):
            raise S25_HWCheckError("The teeth are too wide, reduce Zs, H2 or W3")
    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW25
            A SlotW25 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo()

        slot_pitch = 2 * pi / self.Zs

        alpha_4 = float(2 * arcsin(self.W4 / (2 * Rbo)))
        return slot_pitch - alpha_4
