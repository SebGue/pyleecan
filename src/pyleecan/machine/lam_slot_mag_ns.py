    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        p = self.get_pole_pair_number()

        nb_list = [p]
        # account for notches and bore
        if self.notch is not None:
            for notch in self.notch:
                nb_list.append(notch.comp_periodicity_spatial()[0])

        if self.bore:
            nb_list.append(self.bore.comp_periodicity_spatial()[0])
        if self.yoke:
            nb_list.append(self.yoke.comp_periodicity_spatial()[0])

        # compute the gcd of the list
        if len(nb_list) == 1:
            per_a = nb_list[0]
        else:
            per_a = gcd(nb_list[0], nb_list[1])
            for ii in range(2, len(nb_list)):
                per_a = gcd(per_a, nb_list[ii])
        is_antiper_a = False

        # Account for duct periodicity
        per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)
        per_a = int(per_a)

        return per_a, is_antiper_a
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamSlot import LamSlot


    def comp_surfaces(self):
        """Compute the Lamination surfaces (Slam, Svent, Sslot, Smag)

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Sslot, Smag) [m**2]

        """

        S_dict = LamSlot.comp_surfaces(self)
        Smag = 0
        if self.magnet_north is not None:
            Smag += self.slot.comp_surface_active()
        if self.magnet_south is not None:
            Smag += self.slot_south.comp_surface_active()

        S_dict["Smag"] = Smag

        return S_dict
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
