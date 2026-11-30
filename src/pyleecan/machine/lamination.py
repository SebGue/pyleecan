    # -*- coding: utf-8 -*-

    from ....Methods import NotImplementedYetError


    def get_polar_eq(self):
        """Returns a polar equivalent of the lamination

        Parameters
        ----------
        self : Lamination
            Lamination object

        Returns
        -------
        polar_eq: Lamination
            The polar equivalent of the lamination
        """

        raise NotImplementedYetError("get_polar_eq available only for LamSlotWind for now")

        # A lamination object is already polar (plain cylinder)
        # return type(self)(init_dict=self.as_dict())
    # -*- coding: utf-8 -*-


    def get_Rbo(self):
        """Return the bore lamination radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Rbo: float
            The lamination bore radius [m]

        """

        if self.is_internal:
            return self.Rext
        else:
            return self.Rint
