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
