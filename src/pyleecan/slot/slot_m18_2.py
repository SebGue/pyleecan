    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return 2 * pi / self.Zs
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return 0
