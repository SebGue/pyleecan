    # -*- coding: utf-8 -*-

    from numpy import angle


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        line_list = self.build_geometry()
        Z1 = line_list[0].get_begin()
        Z2 = line_list[-1].get_end()

        return angle(Z2) - angle(Z1)
    # -*- coding: utf-8 -*-

    from numpy import array


    def comp_height(self, Ndisc=200):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo()

        surf = self.get_surface()

        point_list = surf.discretize(Ndisc)
        point_list = array(point_list)
        if self.is_outwards():
            return max(abs(point_list)) - Rbo
        else:
            return Rbo - min(abs(point_list))
    # -*- coding: utf-8 -*-
    from numpy import array


    def comp_height_active(self, Ndisc=200):
        """Compute the height of the active area

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        surf = self.get_surface_active()

        point_list = surf.discretize(Ndisc)
        point_list = abs(array(point_list))

        return max(point_list) - min(point_list)
    # -*- coding: utf-8 -*-
    from numpy import array


    def comp_height_opening(self, Ndisc=200):
        """Compute the height of the opening area (Hslot - Hactive)

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        Hwind: float
            Height of the opening area [m]

        """

        return self.comp_height(Ndisc=Ndisc) - self.comp_height_active(Ndisc=Ndisc)
