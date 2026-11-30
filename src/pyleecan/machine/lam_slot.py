    # -*- coding: utf-8 -*-

    from ....Methods.Machine.LamSlot import *


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        None

        Raises
        _______
        LSC_SlotTooLong
            The Slot is too long for the lamination (HYoke <0)

        LSC_OverlappingSlot
            The Lamination has overlapping slot

        """

        super(type(self), self).check()

        self.slot.check()

        if self.comp_height_yoke() < 0:
            raise LSC_SlotTooLong("The Slot is too long for the lamination " "(HYoke <0)")

        """
        Wt = self.slot.comp_tooth_widths()["WTooth_min"]

        if Wt < 0:
            raise LSC_OverlappingSlot("The Lamination has overlapping slot")
        """
    from numpy import pi


    def comp_angle_d_axis(self):
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis
        By convention the first magnet is +

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        return 0
    # -*- coding: utf-8 -*-


    def comp_height_yoke(self):
        """Compute the yoke height

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        Hy: float
            yoke height [m]

        """
        if self.slot is not None and self.slot.Zs > 0:
            return self.Rext - self.Rint - self.slot.comp_height()
        else:
            return self.Rext - self.Rint
    def comp_radius_mec(self):
        """Compute the mechanical radius of the Lamination [m]

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        Rmec: float
            Mechanical radius [m]
        """

        Rmec = self.get_Rbo()
        if self.slot.is_airgap_active():
            # Part of the active surface is in the airgap
            # => Reduce mechanical airgap
            (Rmin, Rmax) = self.slot.comp_radius()
            if self.is_internal:  # inward Slot
                # Top radius of the magnet
                Rmec = max(Rmec, Rmax)
            else:
                Rmec = min(Rmec, Rmin)

        # Handles key in the airgap
        if self.notch is not None:
            for notch in self.notch:
                if notch.has_key():
                    (Rmin, Rmax) = notch.notch_shape.comp_radius()
                    if self.is_internal:  # inward Slot
                        Rmec = max(Rmec, Rmax)
                    else:
                        Rmec = min(Rmec, Rmin)
        return Rmec
    # -*- coding: utf-8 -*-

    from numpy import pi
    from ....Classes.Lamination import Lamination


    def comp_surfaces(self):
        """Compute the Lamination surfaces (Lamination, Ventilation, Slot).

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Sslot, Syoke, Steeth) [m**2]

        """

        S_dict = Lamination.comp_surfaces(self)
        if self.slot is None:
            Sslot = 0
        else:
            Sslot = self.get_Zs() * self.slot.comp_surface()

        Ryoke = self.get_Ryoke()
        Hyoke = self.comp_height_yoke()
        if self.is_internal:
            S_dict["Syoke"] = pi * ((Ryoke + Hyoke) ** 2 - Ryoke**2) - S_dict["Svent"]
        else:
            S_dict["Syoke"] = pi * (Ryoke**2 - (Ryoke - Hyoke) ** 2) - S_dict["Svent"]

        S_dict["Sslot"] = Sslot
        S_dict["Slam"] -= Sslot
        S_dict["Steeth"] = S_dict["Slam"] - S_dict["Syoke"]
        return S_dict
    # -*- coding: utf-8 -*-


    def get_pole_pair_number(self):
        """Return the number of pair of pole of the Lamination

        Parameters
        ----------
        self : LamSlot
            A LamSlot object

        Returns
        -------
        p: int
            Number of pair of pole

        """

        return self.slot.Zs // 2
    from numpy import pi


    def get_slot_desc_list(self, sym=1, is_bore=True):
        """Returns an ordered description of the slot

        Parameters
        ----------
        self : LamSlot
            A LamSlot object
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

        if self.slot.is_bore != is_bore:
            return list()

        slot_list = list()
        op = self.slot.comp_angle_opening()
        Zs = self.slot.Zs

        for ii in range(Zs // sym):
            slot_dict = dict()
            slot_dict["begin_angle"] = 2 * pi / Zs * ii - op / 2 + pi / Zs
            slot_dict["end_angle"] = 2 * pi / Zs * ii + op / 2 + pi / Zs
            slot_dict["obj"] = self.slot
            slot_dict["lines"] = self.slot.build_geometry()
            # Apply rotation
            for line in slot_dict["lines"]:
                line.rotate((slot_dict["begin_angle"] + slot_dict["end_angle"]) / 2)
            slot_dict["label"] = "slot"
            slot_list.append(slot_dict)

        return slot_list
    from numpy import pi
    from ....Functions.labels import update_RTS_index
    from ....Classes.Lamination import Lamination


    def get_surfaces_closing(self, sym=1):
        """Return the surfaces needed to close the radii of the Lamination

        Parameters
        ----------
        self : LamSlot
            A LamSlot object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        surf_list : list
            List of the closing surfaces
        """

        # Get notches closing surfaces
        close_list = Lamination.get_surfaces_closing(self=self, sym=sym)
        if not hasattr(self.slot, "get_surface_opening"):
            return close_list
        else:  # Get slot closing surfaces (no surface if wedges)
            slot_pitch = 2 * pi / self.slot.Zs
            # for slot to draw
            for ii in range(self.slot.Zs // sym):
                slot_surf = self.slot.get_surface_opening(
                    alpha=slot_pitch * ii + slot_pitch * 0.5
                )
                for jj, surf in enumerate(slot_surf):
                    # Adapt the label
                    surf.label = update_RTS_index(
                        label=surf.label, R_id=None, T_id=jj, S_id=ii
                    )
                    close_list.append(surf)

            return close_list
