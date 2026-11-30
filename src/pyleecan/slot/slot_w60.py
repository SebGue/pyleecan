    # -*- coding: utf-8 -*-

    from ....Methods.Slot.Slot import SlotCheckError
    from ....Methods.Slot.SlotW60 import *


    def check(self):
        """Check that the SlotW60 object is correct

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        None

        Raises
        -------
        S60_InnerCheckError
           Slot 60 is for inner lamination only
        S60_W21CheckError
            You must have W2 < W1
        S60_RCheckError
            You must have R1 <= Rbo
        S60_WindHError
            You must have W3+W4 < H2
        S60_WindWError
            You must have W3 < (W1-W2)/2

        """

        if self.is_outwards():
            raise S60_InnerCheckError("Slot 60 is for inner lamination only")

        if self.W1 <= self.W2:
            raise S60_W21CheckError("You must have W2 < W1")

        if self.R1 > self.get_Rbo():
            raise S60_RCheckError("You must have R1 <= Rbo")

        if self.H3 + self.H4 >= self.H2:
            raise S60_WindHError("You must have W3+W4 < H2")

        if self.W3 >= (self.W1 - self.W2) / 2:
            raise S60_WindWError("You must have W3 < (W1-W2)/2")
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return 2 * pi / self.Zs
    # -*- coding: utf-8 -*-


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        point_dict = self._comp_point_coordinate()
        Z5 = point_dict["Z5"]

        return Rbo - abs(Z5)
    # -*- coding: utf-8 -*-

    from numpy import pi, exp


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW60
            A SlotW60 object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate()
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]

        # Compute the point in the tooth ref
        hsp = pi / self.Zs
        Z4t = Z4 * exp(1j * hsp)
        Zw4t = Z4t - self.H3 + 1j * ((self.W1 - self.W2) / 2 - self.W3)

        return abs(Zw4t) - abs(Z5)
