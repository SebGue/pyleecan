    from numpy import arcsin, exp, cos


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM13
            A SlotM13 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z10|| = W0
        alpha = float(arcsin(self.W0 / (2 * Rbo)))

        Z1 = Rbo * exp(-1j * alpha)

        alpha_lim = 2 * arcsin(self.W1 * 0.5 / self.Rtopm)  # Angle of the top arc
        H_top_arc = self.Rtopm * (1 - cos(alpha_lim / 2))  # Heiht of the top arc
        if self.is_outwards():
            Z2 = Z1 + self.H0
        else:  # inward slot
            Z2 = Z1 - self.H0
        ZM1 = Z2.real - 1j * self.W1 / 2
        if self.is_outwards():
            ZM0 = Z2.real - self.H1
            Zc = ZM0 + self.Rtopm
            ZM2 = ZM1 - self.H1 + H_top_arc
        else:  # inward slot
            ZM0 = Z2.real + self.H1
            Zc = ZM0 - self.Rtopm
            ZM2 = ZM1 + self.H1 - H_top_arc

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM0"] = ZM0
        point_dict["Zc"] = Zc
        # symetry
        point_dict["Z3"] = Z2.conjugate()
        point_dict["Z4"] = Z1.conjugate()
        point_dict["ZM3"] = ZM2.conjugate()
        point_dict["ZM4"] = ZM1.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM13
            A SlotM13 object

        Returns
        -------
        curve_list: list
            A list of 3 Segments

        """
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        # Creation of curve
        curve_list = list()
        if self.H0 > 0:
            curve_list.append(Segment(Z1, Z2))
        curve_list.append(Segment(Z2, Z3))
        if self.H0 > 0:
            curve_list.append(Segment(Z3, Z4))

        return curve_list
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM13 object is correct

        Parameters
        ----------
        self : SlotM13
            A SlotM13 object

        Returns
        -------
        None
        """
        if self.W0 < self.W1:
            raise SlotCheckError("You must have W1 <= W0")
        if 2 * self.Rtopm < self.W1:
            raise SlotCheckError("You must have W1 <= 2*Rtopm")
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM13
            A SlotM13 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W0 / (2 * Rbo)))
