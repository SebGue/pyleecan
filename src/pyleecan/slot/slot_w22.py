    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW22 import *


    def check(self):
        """Check that the SlotW22 object is correct

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        None

        Raises
        -------
        S22_A02CheckError
            You must have W0 <= W2
        S22_SpCheckError
            You must have W2 < 2*pi/Zs
        """
        if self.W2 < self.W0:
            raise S22_A02CheckError("You must have W0 <= W2")

        if 2 * pi / self.Zs <= self.W2:
            raise S22_SpCheckError("You must have W2 < 2*pi/Zs")
    # -*- coding: utf-8 -*-


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return self.W0
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0 + self.H2
    # -*- coding: utf-8 -*-


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW22
            A SlotW22 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2
