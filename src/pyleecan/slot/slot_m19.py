    from numpy import arcsin, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        # alpha is the angle to rotate Z0 so ||Z1,Z4|| = W1
        alpha = float(arcsin(self.W1 / (2 * Rbo)))

        Z1 = Rbo * exp(-1j * alpha)

        if self.is_outwards():
            Zmid = Rbo + self.H0

        else:  # inward slot
            Zmid = Rbo - self.H0

        Z2 = Zmid - 1j * (self.W0 / 2)

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Zmid"] = Zmid
        # symetry
        point_dict["Z3"] = Z2.conjugate()
        point_dict["Z4"] = Z1.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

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
        """
        Check that the SlotM19 object is correct

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------

        """
        pass
    # -*- coding: utf-8 -*-

    from numpy import arcsin


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo()

        return float(2 * arcsin(self.W1 / (2 * Rbo)))
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import sqrt


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        point_dict = self._comp_point_coordinate()
        Zmid = point_dict["Zmid"]
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        Rbo = self.get_Rbo()

        if self.is_outwards():
            return np_abs(sqrt(Z2.real**2 + Z2.imag**2)) - np_abs(Rbo)

        else:
            return self.H0
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import sqrt


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """
        return self.comp_height()
    # -*- coding: utf-8 -*-
    from numpy import arcsin, pi, sin


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        # The bottom is an arc
        alpha = self.comp_angle_opening()
        Sarc = (Rbo**2.0) / 2.0 * (alpha - sin(alpha))

        S1 = abs(Z1.real - Z2.real) * (self.W1 + self.W0) / 2

        if self.is_outwards():
            return S1 - Sarc
        else:
            return S1 + Sarc
    # -*- coding: utf-8 -*-
    from numpy import arcsin, pi, sin


    def comp_surface_active(self):
        """Compute the Slot active inner surface (by analytical computation)

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """
        return self.comp_surface()  # Magnet perfectly match the slot
