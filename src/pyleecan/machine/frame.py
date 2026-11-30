    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_mass(self):
        """Compute the mass of the Frame

        Parameters
        ----------
        self : Frame
            A Frame object

        Returns
        -------
        Mfra: float
            Mass of the Frame [kg]

        """

        Vfra = self.comp_volume()

        # Mass computation
        if Vfra == 0:
            return 0
        else:
            return Vfra * self.mat_type.struct.rho
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surface(self):
        """Compute the surface of the Frame

        Parameters
        ----------
        self : Frame
            A Frame object

        Returns
        -------
        Sfra: float
            Surface of the Frame [m**2]

        """

        # Surface of the external disk
        S_ext = (self.Rext**2) * pi
        # Surface of the internal disk
        S_int = (self.Rint**2) * pi

        return S_ext - S_int
