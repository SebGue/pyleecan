    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotCirc object is correct

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        None
        """
        pass
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]
        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the top of the Slot is an Arc

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        Htot: float
            Height of the slot [m]
        """

        return self.comp_height_active()
    # -*- coding: utf-8 -*-

    from numpy import exp


    def comp_height_active(self):
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotCirc
            A SlotCirc object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]
        """

        if self.is_H0_bore is None:
            self.is_H0_bore = True  # Set default value

        if self.is_H0_bore:
            return self.H0
        else:
            point_dict = self._comp_point_coordinate()
            ZM = point_dict["ZM"]
            Rbo = self.get_Rbo()
            return abs(Rbo - abs(ZM))
