    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM18 object is correct

        Parameters
        ----------
        self : SlotM18
            A SlotM18 object

        Returns
        -------
        None
        """
        pass
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM18
            A SlotM18 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return 2 * pi / self.Zs
