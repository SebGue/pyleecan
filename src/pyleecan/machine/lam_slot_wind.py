    # -*- coding: utf-8 -*-


    def comp_number_phase_eq(self):
        """Compute the equivalent number of phase

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object

        Returns
        -------
        qb: float
            Number of winding phase
        """

        return float(self.winding.qs)
    # -*- coding: utf-8 -*-

    from ....Classes.Lamination import Lamination


    def comp_output_geo(self):
        """Compute the main geometry output

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        output: OutGeoLam
            Main geometry output of the lamintion

        """

        output = Lamination.comp_output_geo(self)
        output.Ksfill = self.comp_fill_factor()
        if self.slot is None:
            output.S_slot = 0
            output.S_slot_wind = 0
        else:
            output.S_slot = self.slot.comp_surface()
            output.S_slot_wind = self.slot.comp_surface_active()
        # output.S_wind_act = self.winding.conductor.comp_surface_active()

        return output
    from numpy import gcd


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination over 2*pi
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """
        # get Lamination periodicity
        per_a, is_antiper_a = super(type(self), self).comp_periodicity_spatial()

        # Angular periodicity
        if self.winding is not None and self.winding.conductor is not None:
            per_a_w, is_antiper_a_w = self.winding.get_periodicity()
            per_a = int(gcd(per_a, per_a_w))
            is_antiper_a = is_antiper_a and is_antiper_a_w

        per_a, is_antiper_a = self.comp_periodicity_duct_spatial(per_a, is_antiper_a)

        return int(per_a), bool(is_antiper_a)
    def comp_resistance_wind(self, T=20):
        """Compute the DC winding resistance per phase without skin effect at average temperature T degC

        Parameters
        ----------
        self : LamSlotWind
            a LamSlotWind object
        T : float
            mean winding temperature [°C], default value is 20°C

        Returns
        -------
        R : float
            DC winding resistance per phase without skin effect [Ohm]
        """

        Zs = self.slot.Zs
        Ntspc = self.winding.comp_Ntsp(Zs)
        # length of the stack including ventilation ducts
        L1vd = self.comp_length()

        # end-winding length on one side for a half-turn
        # TODO implement endwinding length (return Enforced endwinding length)
        Lew = self.winding.comp_length_endwinding()

        # average length of a lamination winding half-turn (one "go" conductor
        # without "return" conductor)
        Lwht = L1vd + 2 * Lew

        # Active surface of conductor
        Sact = self.winding.conductor.comp_surface_active()

        # temperature coefficient and electrical conductivity
        rhow = self.winding.conductor.cond_mat.elec.get_resistivity(T_op=T, T_ref=20)

        # DC winding resistance per phase at specified temperature
        R = (1.0 / self.winding.Npcp) * rhow * (Ntspc * 2 * Lwht) / (Sact)

        return R
    # -*- coding: utf-8 -*-

    from ....Classes.LamSlot import LamSlot


    def comp_surfaces(self):
        """Compute the Lamination surfaces (Slam, Svent, Sslot, Swind)

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Sslot, Swind) [m**2]

        """

        S_dict = LamSlot.comp_surfaces(self)

        if self.slot is not None:
            S_dict["Swind"] = self.get_Zs() * self.slot.comp_surface_active()
            S_dict["Swedge"] = self.get_Zs() * self.slot.comp_surface_wedges()
        else:
            S_dict["Swind"] = 0
            S_dict["Swedge"] = 0

        return S_dict
    # -*- coding: utf-8 -*-

    from ....Classes.LamSlot import LamSlot


    def comp_volumes(self):
        """Compute the Lamination volumes (Vlam, Vvent, Vslot, Vwind)

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object

        Returns
        -------
        V_dict: dict
            Lamination volume dictionary (Vlam, Vvent, Vslot, Vwind) [m**3]

        """

        V_dict = LamSlot.comp_volumes(self)
        Lf = self.comp_length()  # Include radial ventilation ducts
        if self.slot is None:
            V_dict["Vwind"] = 0
            V_dict["Vwedge"] = 0
        else:
            V_dict["Vwind"] = Lf * self.get_Zs() * self.slot.comp_surface_active()
            V_dict["Vwedge"] = Lf * self.get_Zs() * self.slot.comp_surface_wedges()
        return V_dict
    from numpy import linspace, meshgrid, pi, repeat, sum as np_sum, zeros, mean

    from ....Functions.Winding.comp_cond_function import comp_cond_function


    def comp_wind_function(self, angle=None, Na=2048, alpha_mmf0=0, per_a=1):
        """Computation of the winding function for the lamination.
        By convention a tooth is centered on the X axis

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object
        angle : ndarray
            Space discretization to compute the winding functions
        Na : int
            Number of angular points for the winding function (not used if angle is set)
        alpha_mmf0 : float
            Angle to shift the winding function (Default value = 0)
        per_a : int
            Spatial periodicity factor

        Returns
        -------
        wf: ndarray
            Winding function Matrix (qs,Na)
        """

        # Space discretization
        if angle is None:
            angle = linspace(0, pi * 2 / per_a, Na, endpoint=False)
        else:
            Na = angle.size

        qs = self.winding.qs  # number of phases
        # Number of point on rad and tan direction
        Nrad, Ntan = self.winding.get_dim_wind()
        Zs = self.slot.Zs  # Number of slot
        Zs0 = int(Zs / per_a)

        slot_angle = self.slot.comp_angle_active_eq()
        slot_opening = self.slot.comp_angle_opening()

        wind_mat = self.winding.get_connection_mat(Zs)
        # sum wind_mat along Nlay_rad axis
        wind_mat = np_sum(wind_mat, axis=0)

        # angle of the center of the slots
        # By convention a tooth is centered on the X axis
        alpha_slot = linspace(0, 2 * pi / per_a, Zs0, endpoint=False) + pi / Zs

        # angle of the lay in a slot (Nlay point, end and begin excluded)
        alpha_lay = linspace(-slot_angle / 2, slot_angle / 2, Ntan + 1, endpoint=False)[1:]

        if alpha_mmf0 != 0:
            angle = (angle - alpha_mmf0) % (2 * pi)

        wf = zeros((qs, Na))
        for n in range(Ntan):
            # [Na, Zs]
            Xalpha_slot, Xangle = meshgrid(alpha_slot + alpha_lay[n], angle)

            Xwind = zeros((1, Zs0, qs))
            Xwind[0, :, :] = wind_mat[n, 0:Zs0, :]
            # Extended winding matrix [Na, Zs, qs]
            Xwind = repeat(Xwind, Na, axis=0)
            # Single winding function in every slot and angle for nth layer [Na, Zs]
            Xwf = -0.5 * comp_cond_function(Xalpha_slot, slot_opening, Xangle)

            for q in range(qs):
                # winding function of qth phase (sum over layers) [qs, Na]
                wf[q, :] += np_sum(Xwind[:, :, q] * Xwf, axis=1)

        if per_a > 1:
            wf = wf - mean(wf, axis=1)[:, None]

        return wf
    # -*- coding: utf-8 -*-
    from ....Classes.SlotW22 import SlotW22


    def get_polar_eq(self):
        """Returns a polar equivalent of the lamination

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object to convert to polar

        Returns
        -------
        polar_eq: LamSlotWind
            The polar equivalent of the lamination
        """

        # Copy the lamination
        polar_eq = type(self)(init_dict=self.as_dict())

        # Compute the polar dimension of the slot
        Hwind = self.slot.comp_height_active()
        Histhmus = self.slot.comp_height() - Hwind
        Wwind = self.slot.comp_angle_active_eq()
        Wisthmus = self.slot.comp_angle_opening()

        polar_eq.slot = SlotW22(
            Zs=self.slot.Zs, H0=Histhmus, W0=Wisthmus, H2=Hwind, W2=Wwind
        )

        # TODO: Polar eq for ventilations ?
        polar_eq.axial_vent = list()

        return polar_eq
