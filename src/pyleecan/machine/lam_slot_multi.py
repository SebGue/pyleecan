    # -*- coding: utf-8 -*-

    from ....Methods.Machine.LamSlotMulti import LamSlotMultiAlphaError
    from numpy import pi


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object

        Returns
        -------
        None
        """

        super(type(self), self).check()

        # Check all the slots
        for slot in self.slot_list:
            slot.check()

        #
        if len(self.alpha.shape) > 1:
            raise LamSlotMultiAlphaError("Alpha should have be a vector (1D array)")
        if len(self.alpha) != len(self.slot_list):
            raise LamSlotMultiAlphaError("Alpha should have the same length as slot_list")
        if self.alpha[0] < 0:
            raise LamSlotMultiAlphaError(
                "Alpha should be an ordered array with values between 0 and 2*pi"
            )
        for ii in range(len(self.alpha) - 1):
            if self.alpha[ii] > self.alpha[ii + 1]:
                raise LamSlotMultiAlphaError(
                    "Alpha should be an ordered array with values between 0 and 2*pi"
                )
        if self.alpha[-1] > 2 * pi:
            raise LamSlotMultiAlphaError(
                "Alpha should be an ordered array with values between 0 and 2*pi"
            )
    # -*- coding: utf-8 -*-


    def comp_height_yoke(self):
        """Compute the yoke height

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object

        Returns
        -------
        Hy: float
            yoke height [m]

        """
        H = 0
        for slot in self.slot_list:
            H = max(H, slot.comp_height())
        return self.Rext - self.Rint - H
    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        if self.sym_dict_enforced is not None:
            self.get_logger().debug("Enforcing symmetry for LamSlotMulti")
            return (
                self.sym_dict_enforced["per_a"],
                self.sym_dict_enforced["is_antiper_a"],
            )
        else:
            # Zs = self.get_Zs()
            is_aper = False
            # TODO compute it
            self.get_logger().debug("Symmetry not available yet for LamSlotMulti")
            return 1, is_aper
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.Lamination import Lamination


    def comp_surfaces(self):
        """Compute the Lamination surfaces (Lamination, Ventilation, Slot).

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Sslot) [m**2]

        """

        S_dict = Lamination.comp_surfaces(self)
        Sslot = 0
        for slot in self.slot_list:
            Sslot += slot.comp_surface()

        S_dict["Sslot"] = Sslot
        S_dict["Slam"] -= Sslot
        return S_dict
