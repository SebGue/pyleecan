    def comp_surface_opening(self, Ndisc=200):
        """Compute the Slot opening surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """

        surf_list = self.get_surface_opening()

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S
    def comp_surface_wedges(self, Ndisc=200):
        """Compute the Slot wedges surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        S: float
            Slot wedges surface [m**2]

        """

        surf_list = self.get_surface_wedges()

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S
    def comp_width(self):
        """Compute the average width of the Slot by dividing its surface by its height

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        W2: float
            Average width of the slot [m]
        """

        S = self.comp_surface()

        H = self.comp_height()

        return S / H
    from numpy import pi


    def comp_width_opening(self, is_curved=False):
        """Compute the average opening width of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
        is_curved : bool
            width opening curved or straight

        Returns
        -------
        W0: float
            Average opening width of the slot [m] or [rad]
        """

        if is_curved:
            R = self.get_Rbo()
            alpha = self.comp_angle_opening()
            Zs = self.parent.get_Zs()
            return 2 * pi * R / Zs - alpha * R
        else:
            line_list = self.build_geometry()
            Z1 = line_list[0].get_begin()
            Z2 = line_list[-1].get_end()
            return abs(Z2 - Z1)
