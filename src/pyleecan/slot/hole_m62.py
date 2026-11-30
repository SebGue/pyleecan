    # -*- coding: utf-8 -*-


    def comp_surface_magnet_id(self, index):
        """Compute the surface of the hole magnet of the corresponding index

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object
        index : int
            Index of the magnet to compute the surface

        Returns
        -------
        Smag: float
            Surface of the Magnet [m**2]
        """

        if index != 0:
            raise Exception("Only one magnet for HoleM62")
        if self.magnet_0 is not None:
            return self.comp_surface()  # Full magnet, no air
        return 0
    def has_magnet(self):
        """Return if the Hole has magnets

        Parameters
        ----------
        self : HoleM62
            A HoleM62 object

        Returns
        -------
        has_magnet : bool
            True if the magnets are not None
        """

        return self.magnet_0 is not None
