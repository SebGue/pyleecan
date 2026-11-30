    # -*- coding: utf-8 -*-

    from ....Methods.Slot.SlotW62 import *


    def check(self):
        """Check that the SlotW62 object is correct

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        None
        Raises
        -------
        S62_InnerCheckError
            Slot 62 is for inner lamination only

        """
        if self.is_outwards():
            raise S62_InnerCheckError("Slot 62 is for inner lamination only")

        if self.H3 + self.H2 > self.H0:
            raise S62_WindHError("You must have H3+H2 < H0")

        if self.W0 == 0:
            raise S62_W0Error("You must have W0 > 0")

        if self.W1 == 0:
            raise S62_W1Error("You must have W1 > 0")

        if self.H1 == 0:
            raise S62_H1Error("You must have H1 > 0")

        if self.W2 == 0:
            raise S62_W2Error("You must have W2 > 0")

        if self.H2 == 0:
            raise S62_H2Error("You must have H2 > 0")
    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        slot_pitch = 2 * pi / self.Zs
        tooth_angle = 2 * arcsin(self.W1 / (2 * self.get_Rbo()))

        return slot_pitch - tooth_angle
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]

        return Rbo - abs(Z4)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW62
            A SlotW62 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        return abs(Zw1 - Zw2)
