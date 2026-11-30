    def comp_length_endwinding(self):
        """Compute the Winding overhang length on one side for a half-turn[m]

        Parameters
        ----------
        self: Winding
            A Winding object

        Returns
        -------
        Lewout : float
            End-winding length on one side for a half-turn [m].
        """

        if self.end_winding is None:
            return self.Lewout
        else:
            return self.Lewout + self.end_winding.comp_length()
    # -*- coding: utf-8 -*-
    from ....Methods.Machine.Winding import WindingError


    def comp_Ncps(self):
        """Compute the number of conductors per slot

        Parameters
        ----------
        self : Winding
            A Winding object

        Returns
        -------
        Ncps: float
            Number of conductors per slot

        """
        Ncps_ = abs(self.get_connection_mat().sum(axis=(0, 1))).sum(axis=1)
        Ncps = Ncps_.mean()

        if Ncps_.std() != 0:
            self.get_logger().warning(
                "LamSlotWind.comp_fill_factor: "
                "Uneven number of conductors per slot. "
                + "Max. number of conductors will be used to compute slot fill factor."
            )
            Ncps = Ncps_.max()

        return Ncps
