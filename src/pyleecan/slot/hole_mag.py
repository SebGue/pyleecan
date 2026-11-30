    # -*- coding: utf-8 -*-


    def comp_surface_magnets(self):
        """Compute the surface of all the magnet(s)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object

        Returns
        -------
        Smag: float
            Surface of all the Magnet(s) [m**2]
        """

        mag_list = self.get_magnet_list()
        Smag = 0
        for ii in range(len(mag_list)):
            Smag += self.comp_surface_magnet_id(ii)
        return Smag
    def comp_volume_magnets(self):
        """Compute the volume of the hole magnets (some of them may be missing)

        Parameters
        ----------
        self : HoleMag
            A HoleMag object

        Returns
        -------
        Vmag: float
            volume of the magnets [m**3]
        """

        V = 0
        mag_list = self.get_magnet_list()
        for ii, mag in enumerate(mag_list):
            if mag is not None:
                Smag = self.comp_surface_magnet_id(ii)
                if mag.Lmag is None:
                    Lmag = self.parent.L1
                else:
                    Lmag = mag.Lmag
                V += Smag * Lmag

        return V
