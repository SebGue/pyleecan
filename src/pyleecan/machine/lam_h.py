    def set_Lmag(self, value):
        """Set the Length of the magnet

        Parameters
        ----------
        self : LamH
            A LamH object
        value : float
            Value to set [m]
        """

        for hole in self.get_hole_list():
            mag_dict = hole.get_magnet_dict()
            for mag in mag_dict.values():
                mag.Lmag = value
    def set_pole_pair_number(self, p):
        """Set the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamH
            A LamH object
        p: int
            Number of pair of pole

        """

        for hole in self.get_hole_list():
            hole.Zh = 2 * p
