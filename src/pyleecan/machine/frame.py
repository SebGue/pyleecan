    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_volume(self):
        """Compute the volume of the Frame

        Parameters
        ----------
        self : Frame
            A Frame object

        Returns
        -------
        Vfra: float
            Volume of the Frame [m**3]

        """

        Sfra = self.comp_surface()
        if self.Lfra is None:
            return 0
        else:
            return Sfra * self.Lfra
    # -*- coding: utf-8 -*-


    def get_length(self):
        """Return the length of the Frame

        Parameters
        ----------
        self : Frame
            A Frame object

        Returns
        -------
        length: float
            Length of the frame

        """

        if self.comp_height_eq() > 0:
            return self.Lfra
        else:
            return 0
