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
