    from ....Functions.labels import decode_label


    def get_magnet_by_label(self, label=None, label_dict=None):
        """Return the magnet corresponding to the label

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object
        label : str
            A surface id (ex Rotor-0_Magnet_R0-T0-S0)
        label_dict : dict
            Split dict of the label (to avoid decoding twice)

        Returns
        -------
        mag : Magnet
            The corresponding magnet object
        """

        # Decode the magnet label
        if label_dict is None and label is None:
            raise Exception("label_dict and label can't be both at None")
        if label_dict is None:
            label_dict = decode_label(label)

        if label_dict["S_id"] % 2 == 0:
            return self.magnet_north
        else:
            return self.magnet_south
    from numpy import pi


    def get_slot_desc_list(self, sym=1, is_bore=True):
        """Returns an ordered description of the slot

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object
        sym: int
            Number of symmetry
        is_bore : bool
            True generate desc of bore, else yoke

        Returns
        -------
        slot_desc : list
            trigo ordered list of dictionary with key:
                "begin_angle" : float [rad]
                "end_angle" : float [rad]
                "obj" : Slot / None for Radius
                "lines : lines corresponding to the radius part
                "label" : Radius/Notch/Slot
        """

        if self.slot.is_bore != is_bore and self.slot_south.is_bore != is_bore:
            return list()

        slot_list = list()
        opN = self.slot.comp_angle_opening()
        opS = self.slot_south.comp_angle_opening()
        Zs = self.slot.Zs

        for ii in range(Zs // sym):
            if ii % 2 == 0 and self.slot.is_bore == is_bore:  # North
                slot_dict = dict()
                slot_dict["begin_angle"] = 2 * pi / Zs * ii - opN / 2 + pi / Zs
                slot_dict["end_angle"] = 2 * pi / Zs * ii + opN / 2 + pi / Zs
                slot_dict["obj"] = self.slot
                slot_dict["lines"] = self.slot.build_geometry()
                # Apply rotation
                for line in slot_dict["lines"]:
                    line.rotate((slot_dict["begin_angle"] + slot_dict["end_angle"]) / 2)
                slot_dict["label"] = "slot"
                slot_list.append(slot_dict)
            elif ii % 2 == 1 and self.slot_south.is_bore == is_bore:  # South
                slot_dict = dict()
                slot_dict["begin_angle"] = 2 * pi / Zs * ii - opS / 2 + pi / Zs
                slot_dict["end_angle"] = 2 * pi / Zs * ii + opS / 2 + pi / Zs
                slot_dict["obj"] = self.slot_south
                slot_dict["lines"] = self.slot_south.build_geometry()
                # Apply rotation
                for line in slot_dict["lines"]:
                    line.rotate((slot_dict["begin_angle"] + slot_dict["end_angle"]) / 2)
                slot_dict["label"] = "slot"
                slot_list.append(slot_dict)
        return slot_list
    def set_Lmag(self, value):
        """Set the Length of the magnet

        Parameters
        ----------
        self : LamSlotMagNS
            A LamSlotMagNS object
        value : float
            Value to set [m]
        """

        self.magnet_north.Lmag = value
        self.magnet_south.Lmag = value
