    # -*- coding: utf-8 -*-

    from ....Methods.Slot.SlotW63 import *


    def check(self):
        """Check that the SlotW63 object is correct

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        None
        Raises
        -------
        S63_InnerCheckError
            Slot 63 is for inner lamination only

        """
        if self.is_outwards():
            raise S63_InnerCheckError("Slot 63 is for inner lamination only")

        if self.W0 >= self.W1:
            raise S63_W0CheckError("You must have W1 > W0")

        if self.H0 == 0:
            raise S63_H0CheckError("You must have H0 > 0")

        if self.W0 == 0:
            raise S63_W0CheckError("You must have W0 > 0")
    # -*- coding: utf-8 -*-

    from numpy import pi, arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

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
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]
        Z4 = point_dict["Z4"]

        return Rbo - abs((Z5 + Z4) / 2)
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW63
            A SlotW63 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Zw1 = point_dict["Zw1"]
        Zw2 = point_dict["Zw2"]

        return abs(Zw1 - Zw2)
