    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM10 object is correct

        Parameters
        ----------
        self : SlotM10
            A SlotM10 object

        Returns
        -------
        None
        """

        if self.W1 is not None and self.W0 < self.W1:
            raise SlotCheckError("You must have W1 <= W0")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM10
            A SlotM10 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
