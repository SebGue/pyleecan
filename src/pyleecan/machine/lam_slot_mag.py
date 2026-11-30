    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.LamSlot import LamSlot


    def comp_volumes(self):
        """Compute the Lamination volumes (Vlam, Vvent, Vslot, Vmag)

        Parameters
        ----------
        self : LamSlotMag
            A LamSlotMag object

        Returns
        -------
        V_dict: dict
            Lamination surface dictionary (Vlam, Vvent, Vslot, Vmag) [m**3]

        """

        V_dict = LamSlot.comp_volumes(self)
        Vmag = self.slot.comp_surface_active() * self.magnet.Lmag

        V_dict["Vmag"] = Vmag

        return V_dict
    from numpy import unique


    def get_all_mag_obj(self):
        """Return all the magnet object for all the layers

        Parameters
        ----------
        self : LamSlotMag
            A LamSlotMag object

        Returns
        -------
        mag_list : [Magnet]
            List of magnet object to define
        """

        mag_list = list()
        if self.mur_lin_matrix is None and self.Brm20_matrix is None:
            return [self.magnet]
        elif self.mur_lin_matrix is not None:
            _, index_unique = unique(self.mur_lin_matrix, return_index=True)
            for ii, flat_index in enumerate(index_unique):
                mag_list.append(self.magnet.copy())
                mag_list[-1].mat_type.name = "Magnet_" + str(ii + 1)
                mag_list[-1].mat_type.mag.mur_lin = self.mur_lin_matrix.flat[flat_index]
                # Assume that if a magnet has a different mur_lin, it has a different Brm20
                # So unique is applied only on mur (no cross unique check)
                if self.Brm20_matrix is not None:
                    mag_list[-1].mat_type.mag.Brm20 = self.Brm20_matrix.flat[flat_index]
        else:  # Only change Brm20
            Brm20_val = unique(self.Brm20_matrix)
            for ii, Brm20 in enumerate(Brm20_val):
                mag_list.append(self.magnet.copy())
                mag_list[-1].mat_type.mag.Brm20 = Brm20
                mag_list[-1].mat_type.name = "Magnet_" + str(ii + 1)
                name_index += 1

        return mag_list
    from ....Functions.labels import decode_label


    def get_magnet_by_label(self, label=None, label_dict=None):
        """Return the magnet corresponding to the label

        Parameters
        ----------
        self : LamSlotMag
            A LamSlotMag object
        label : str
            A surface id (ex Rotor-0_Magnet_R0-T0-S0)
        label_dict : dict
            Split dict of the label (to avoid decoding twice)

        Returns
        -------
        mag : Magnet
            The corresponding magnet object
        """

        # Usual case, all magnets are the same
        if self.mur_lin_matrix is None and self.Brm20_matrix is None:
            return self.magnet

        # Decode the magnet label
        if label_dict is None and label is None:
            raise Exception("label_dict and label can't be both at None")
        if label_dict is None:
            label_dict = decode_label(label)

        # Find the correct magnet to return
        mag_list = self.get_all_mag_obj()
        if self.mur_lin_matrix is not None:
            mur = self.mur_lin_matrix[
                label_dict["R_id"], label_dict["T_id"], label_dict["S_id"]
            ]
            mur_list = [mag.mat_type.mag.mur_lin for mag in mag_list]
            return mag_list[mur_list.index(mur)]
        elif self.Brm20_matrix is not None:
            Brm20 = self.Brm20_matrix[
                label_dict["R_id"], label_dict["T_id"], label_dict["S_id"]
            ]
            Brm20_list = [mag.mat_type.mag.Brm20 for mag in mag_list]
            return mag_list[Brm20_list.index(Brm20)]
    def set_Lmag(self, value):
        """Set the Length of the magnet

        Parameters
        ----------
        self : LamSlotMag
            A LamSlotMag object
        value : float
            Value to set [m]
        """

        self.magnet.Lmag = value
