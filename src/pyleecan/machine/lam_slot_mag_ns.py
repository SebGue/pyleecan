    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamSlot import LamSlot


    def comp_volumes(self):
        """Compute the Lamination volumes (Vlam, Vvent, Vslot, Vmag)

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object

        Returns
        -------
        V_dict: dict
            Lamination surface dictionary (Vlam, Vvent, Vslot, Vmag) [m**3]

        """

        V_dict = LamSlot.comp_volumes(self)
        Vmag = 0
        if self.magnet_north is not None:
            Vmag += self.slot.comp_surface_active() * self.magnet_north.Lmag
        if self.magnet_south is not None:
            Vmag += self.slot_south.comp_surface_active() * self.magnet_south.Lmag

        V_dict["Vmag"] = Vmag

        return V_dict
    from numpy import unique


    def get_all_mag_obj(self):
        """Return all the magnet object for all the layers

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object

        Returns
        -------
        mag_list : [Magnet]
            List of magnet object to define
        """

        if self.mur_lin_matrix is None and self.Brm20_matrix is None:
            if len(self.magnet_north.compare(self.magnet_south)) > 0:
                return [self.magnet_north, self.magnet_south]
            else:
                return [self.magnet_north]
        else:
            raise NotImplementedError(
                "Error, Magnet matrix is not available yet for uneven North/South machines"
            )
