    # -*- coding: utf-8 -*-


    def get_Ryoke(self):
        """Return the yoke lamination radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Ryoke: float
            The lamination yoke radius [m]

        """

        if self.is_internal:
            return self.Rint
        else:
            return self.Rext
    def get_surfaces_closing(self, sym=1):
        """Return the surfaces needed to close the radii of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        surf_list : list
            List of the closing surfaces
        """

        # No notch when bore shape
        if self.bore is None:
            return self.get_notches_surf(sym=sym)
        else:
            return list()
    def has_key(self):
        """Check if a there is key in the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        has_key : bool
            True if the Lamination has at least one key
        """

        if self.notch is None:
            return False
        return any([notch.has_key() for notch in self.notch])
    def has_notch(self, is_bore):
        """Check if notches are set on the requested radius

        Parameters
        ----------
        self : Lamination
            A Lamination object
        is_bore : bool
            True check notch on bore radius, else on yoke

        Returns
        -------
        has_notch : bool
            True if notches are set on the requested radius
        """

        if self.notch is None or len(self.notch) == 0:
            return False

        # notch_shape.is_bore = None => Default is True
        if is_bore:
            return any([notch.notch_shape.is_bore in [True, None] for notch in self.notch])
        else:
            return any([notch.notch_shape.is_bore == False for notch in self.notch])
