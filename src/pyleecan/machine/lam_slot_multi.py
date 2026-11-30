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
    # -*- coding: utf-8 -*-


    def get_pole_pair_number(self):
        """Return the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object

        Returns
        -------
        p: int
            Number of pair of pole

        """

        return self.get_Zs() // 2
    def get_slot_desc_list(self, sym=1, is_bore=True):
        """Returns an ordered description of the slot

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object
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

        slot_list = list()
        for ii in range(len(self.slot_list) // sym):
            if self.slot_list[ii].is_bore == is_bore:
                slot = self.slot_list[ii]
                op = slot.comp_angle_opening()
                lines = slot.build_geometry()
                # Apply rotation
                for line in lines:
                    line.rotate(self.alpha[ii])
                bore_dict = dict()
                bore_dict["begin_angle"] = self.alpha[ii] - op / 2
                bore_dict["end_angle"] = self.alpha[ii] + op / 2
                bore_dict["obj"] = slot
                bore_dict["lines"] = lines
                bore_dict["label"] = "Slot"
                slot_list.append(bore_dict)

        return slot_list
    # -*- coding: utf-8 -*-

    from numpy import pi, angle, exp

    from ....Classes.Circle import Circle
    from ....Classes.SurfLine import SurfLine
    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment


    def get_Zs(self):
        """Return the number of Slot of the Lamination

        Parameters
        ----------
        self : LamSlotMulti
            a LamSlotMulti object

        Returns
        -------
        Zs : float
            Number of Slot

        """

        return len(self.slot_list)
    def has_slot(self, is_bore=True):
        """Return if the lamination has slot on the requested radius
        (notches not taken into account, cf has_notch)

        Parameters
        ----------
        self : LamSlotMulti
            A LamSlotMulti object
        is_bore : bool
            True check if there are slots on the bore, else yoke

        Returns
        -------
        has_slot : bool
            True if the lamination has slot on the requested radius
        """

        if self.slot_list is None or len(self.slot_list) == 0:
            return False

        # notch_shape.is_bore = None => Default is True
        if is_bore:
            return any([slot.is_bore in [None, True] for slot in self.slot_list])
        else:
            return any([slot.is_bore == False for slot in self.slot_list])
