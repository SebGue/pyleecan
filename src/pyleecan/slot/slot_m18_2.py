    from numpy import pi, exp


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo()

        sp = 2 * pi / self.Zs
        Z1 = Rbo * exp(-1j * sp / 2)
        ZM1 = Rbo * exp(-1j * sp / 2)

        if self.is_outwards():
            ZM2 = (Rbo - self.H0_bore) * exp(-1j * sp / 2)
            ZM3 = (Rbo - self.H0_bore - self.H0_gap) * exp(-1j * sp / 2)
        else:  # inward slot
            ZM2 = (Rbo + self.H0_bore) * exp(-1j * sp / 2)
            ZM3 = (Rbo + self.H0_bore + self.H0_gap) * exp(-1j * sp / 2)

        point_dict = dict()
        point_dict["Z1"] = Z1
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM3"] = ZM3
        # symetry
        point_dict["Z2"] = Z1.conjugate()
        point_dict["ZM4"] = ZM3.conjugate()
        point_dict["ZM5"] = ZM2.conjugate()
        point_dict["ZM6"] = ZM1.conjugate()

        return point_dict
    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        curve_list: list
            A list of one Arc

        """
        Rbo = self.get_Rbo()
        point_dict = self._comp_point_coordinate()
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        # Creation of curve
        curve_list = list()
        curve_list.append(Arc1(Z1, Z2, Rbo, is_trigo_direction=True))

        return curve_list
