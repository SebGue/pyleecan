    # -*- coding: utf-8 -*-

    from numpy import arcsin, pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW24 import *


    def check(self):
        """Check that the SlotW24 object is correct

        Parameters
        ----------
        self : SlotW24
            A SlotW24 object

        Returns
        -------
        None

        Raises
        -------
        S24_W3CheckError
            The teeth are too wide, reduce Zs or W3
        S24_HWCheckError
            The teeth are too wide, reduce Zs, H2 or W3
        """
        Rbo = self.get_Rbo()

        if 2 * arcsin(self.W3 / (2 * Rbo)) > 2 * pi / self.Zs:
            raise S24_W3CheckError("The teeth are too wide, reduce Zs or W3")

        if (
            not self.is_outwards()
            and 2 * arcsin(self.W3 / (2 * Rbo - self.H2)) > 2 * pi / self.Zs
        ):
            raise S24_HWCheckError("The teeth are too wide, reduce Zs, H2 or W3")
    # -*- coding: utf-8 -*-
    from numpy import arcsin, pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW24
            A SlotW24 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        alpha = float(arcsin(self.W3 / (2 * self.get_Rbo())))
        return 2 * pi / self.Zs - 2 * alpha
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW24
            A SlotW24 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.comp_height_active()
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW24
            A SlotW24 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Rbo = self.get_Rbo()
        return abs(Rbo - abs(point_dict["Z2"]))
