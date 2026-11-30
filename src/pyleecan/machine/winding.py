    def clean(self):
        """Clean the internal properties (wind_mat and periodicity)

        Parameters
        ----------
        self : Winding
            A Winding object
        """
        self.wind_mat = None
        self.per_a = None
        self.is_aper_a = None
    from numpy import sign, swapaxes, zeros

    from ....Classes._swat_em import datamodel
    from ....Methods.Machine.Winding import WindingError


    def comp_connection_mat(self, Zs=None, p=None):
        """Compute the Winding Matrix for

        Parameters
        ----------
        self : Winding
            A: Winding object
        Zs : int
            Number of Slot (Integer >0)
        p : int
            Number of pole pairs (Integer >0)

        Returns
        -------
        wind_mat: numpy.ndarray
            Winding Matrix (1, 1, Zs, qs)

        Raises
        ------
        WindingT2DefNtError
            Zs/qs/2 must be an integer

        """

        if Zs is None:
            if not hasattr(self.parent, "slot") and not hasattr(self.parent, "slot_list"):
                raise WindingError("The Winding object must be in a Lamination object.")

            Zs = self.parent.get_Zs()

        if p is None:
            if self.parent is None:
                raise WindingError("The Winding object must be in a Lamination object.")

            p = self.parent.get_pole_pair_number()

        assert Zs > 0, "Zs must be >0"
        assert Zs % 1 == 0, "Zs must be an integer"

        assert p > 0, "p must be >0"
        assert p % 1 == 0, "p must be an integer"

        qs = self.qs  # Phase Number

        Ntcoil = self.Ntcoil  # number of turns per coils

        Nlayer = self.Nlayer  # number of layers

        # Coil pitch (or coil span)
        if self.coil_pitch in [0, None]:
            # Number of slots per pole and per phase
            spp = Zs / (2 * p * qs)
            if spp > 0.5:
                # distributed winding
                self.coil_pitch = int(qs * spp)
            else:
                # tooth concentrated winding
                self.coil_pitch = 1

        # generate a datamodel for the winding
        wdg = datamodel()

        # generate winding from inputs
        wdg.genwdg(Q=Zs, P=2 * p, m=qs, layers=Nlayer, turns=Ntcoil, w=self.coil_pitch)

        # init connexion matrix
        wind_mat = zeros((Nlayer, 1, Zs, qs))

        # get connexion matrix from swat-em
        wind_mat_swat = wdg.get_phases()

        # perform checks
        assert p == wdg.get_num_polepairs(), (
            "number of pole pairs is not as requested (returned "
            + str(wdg.get_num_polepairs())
            + " expected "
            + str(p)
            + ")"
        )
        assert qs == wdg.get_num_phases(), (
            "number of phases is not as requested (returned "
            + str(wdg.get_num_phases())
            + " expected "
            + str(qs)
            + ")"
        )

        # convert swat-em connexion matrix to pyleecan connexion matrix
        for qq, phase in enumerate(wind_mat_swat):
            for ll, layer in enumerate(phase):
                if len(layer) > 0:
                    for cond in layer:
                        wind_mat[Nlayer - ll - 1, 0, abs(cond) - 1, qq] = (
                            sign(cond) * Ntcoil
                        )

        # permute radial and tangential layers if coil span is 1
        if wdg.get_coilspan() == 1:
            wind_mat = swapaxes(wind_mat, 0, 1)

        # check that requested number of parallel connections is feasible
        Npcp_list = wdg.get_parallel_connections()
        if self.Npcp is None:
            self.Npcp = Npcp_list[0]
        elif self.Npcp > 2 * p:
            # self.Npcp = 2 * p
            self.get_logger().warning(
                "Number of parallel circuits per phase should be < 2*p, current value is: "
                + str(self.Npcp)
            )
        # if self.Npcp not in Npcp_list:

        #     if self.Npcp is not None:
        #         self.get_logger().warning(
        #             "Requested number of parallel circuits per phase is not feasible, assign it to: "
        #             + str(Npcp_list[0])
        #         )

        #     self.Npcp = Npcp_list[0]

        # enforce the number of layers if it is not as requested
        Nlayer_actual = wdg.get_num_layers()
        if self.Nlayer != Nlayer_actual:
            self.Nlayer = Nlayer_actual
            self.get_logger().info(
                "Requested number of layers is not feasible, assign it to: "
                + str(Nlayer_actual)
            )

        # get periodicities
        # self.per_a = wdg.get_periodicity_t()
        # self.is_aper_a = wdg.get_is_symmetric()

        # To check periodicities swat-em / pyleecan definitions
        self.per_a, self.is_aper_a = self.comp_periodicity(wind_mat=wind_mat)
        # if is_aper_a:  # Different def for Anti per
        #     per_a = per_a / 2
        # if self.per_a != per_a or self.is_aper_a != is_aper_a:
        #     self.get_logger().warning(
        #         "(Anti-)periodicity calculated by pyleecan and SWAT_EM differs"
        #     )

        # Set default values
        if self.is_reverse_wind is None:
            self.is_reverse_wind = False
        if self.Nslot_shift_wind is None:
            self.Nslot_shift_wind = 0

        return wind_mat
    def comp_length_endwinding(self):
        """Compute the Winding overhang length on one side for a half-turn[m]

        Parameters
        ----------
        self: Winding
            A Winding object

        Returns
        -------
        Lewout : float
            End-winding length on one side for a half-turn [m].
        """

        if self.end_winding is None:
            return self.Lewout
        else:
            return self.Lewout + self.end_winding.comp_length()
    # -*- coding: utf-8 -*-
    from ....Methods.Machine.Winding import WindingError


    def comp_Ncps(self):
        """Compute the number of conductors per slot

        Parameters
        ----------
        self : Winding
            A Winding object

        Returns
        -------
        Ncps: float
            Number of conductors per slot

        """
        Ncps_ = abs(self.get_connection_mat().sum(axis=(0, 1))).sum(axis=1)
        Ncps = Ncps_.mean()

        if Ncps_.std() != 0:
            self.get_logger().warning(
                "LamSlotWind.comp_fill_factor: "
                "Uneven number of conductors per slot. "
                + "Max. number of conductors will be used to compute slot fill factor."
            )
            Ncps = Ncps_.max()

        return Ncps
    # -*- coding: utf-8 -*-
    from ....Methods.Machine.Winding import WindingError


    def comp_Ncspc(self, Zs=None):
        """Compute the number of coils in series per parallel circuit

        Parameters
        ----------
        self : Winding
            A Winding object
        Zs : int
            number of slot

        Returns
        -------
        Ncspc: float
            Number of coils in series per parallel circuit

        """
        if Zs is None:
            if self.parent is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object."
                )

            if self.parent.slot is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object with Slot."
                )

            Zs = self.parent.slot.Zs

        (Nrad, Ntan) = self.get_dim_wind()
        Ncspc = Zs * Nrad * Ntan / (2.0 * self.qs * self.Npcp)

        return Ncspc
    # -*- coding: utf-8 -*-
    from ....Methods.Machine.Winding import WindingError


    def comp_Ntsp(self, Zs=None):
        """Compute the number of turns in series per phase

        Parameters
        ----------
        self : Winding
            A Winding object
        Zs : int
            Number of slot

        Returns
        -------
        Ntspc: float
            Number of turns in series per phase

        """
        if Zs is None:
            if self.parent is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object."
                )

            if self.parent.slot is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object with Slot."
                )

            Zs = self.parent.slot.Zs

        # effective number of turns in series per phase from connection matrix
        Ntspc_eff_ = (
            abs(self.get_connection_mat(Zs).sum(axis=(0, 1))).sum(axis=0) / self.Npcp / 2
        )
        if Ntspc_eff_.std() != 0:
            self.get_logger().warning(
                "Winding.comp_Ntsp: "
                "Uneven number of turns in series per phase. "
                + "Mean number of turns will be used."
            )

        Ntspc_eff = Ntspc_eff_.mean()

        return Ntspc_eff
    from numpy import squeeze, abs as np_abs, mod, where, all as np_all, gcd
    from numpy.fft import fft


    def comp_periodicity(self, wind_mat=None):
        """Computes the winding matrix (anti-)periodicity

        Parameters
        ----------
        self : Winding
            A Winding object
        wind_mat : ndarray
            Winding connection matrix

        Returns
        -------
        per_a: int
            Number of spatial periods of the winding
        is_aper_a: bool
            True if the winding is anti-periodic over space

        """

        if wind_mat is None:
            wind_mat = self.get_connection_mat()

        assert wind_mat.ndim == 4, "dim 4 expected for wind_mat"

        Zs = wind_mat.shape[2]  # Number of Slot
        qs = wind_mat.shape[3]  # Number of phase

        # Summing on all the layers (Nlay_r and Nlay_theta)
        wind_mat2 = wind_mat
        # Avoid to squeeze qs=1 (WRSM)
        if wind_mat.shape[1] == 1:
            wind_mat2 = squeeze(wind_mat2, 1)
        if wind_mat.shape[0] == 1:
            wind_mat2 = squeeze(wind_mat2, 0)

        if wind_mat2.ndim == 4:  # rad and tan > 2
            Nlay = wind_mat2.shape[0] * wind_mat2.shape[1]
            wind_mat2 = wind_mat2.reshape((Nlay, Zs, qs))
        elif wind_mat2.ndim == 2:
            Nlay = 1
            wind_mat2 = wind_mat2[None, :, :]
        else:
            Nlay = wind_mat2.shape[0]

        Nperw = Zs  # Number of electrical period of the winding
        is_aper = True  # True if winding pattern is anti-periodic

        # Looking for the periodicity of each phase
        for q in range(qs):
            # Looking for the periodicity of each layer
            for l in range(Nlay):
                # FFT of connectivity array for the given layer and phase
                wind_mat_ql_fft = fft(wind_mat2[l, :, q])
                # Find indices of nonzero amplitudes
                I0 = where(np_abs(wind_mat_ql_fft) > 1e-3)[0]
                if len(I0) == 0:  # This phase is not present in this layer
                    pass  # No impact on symmetry
                else:
                    # Periodicity is given by the non zero lowest order
                    Nperw_ql = I0[0] if I0[0] != 0 else I0[1]
                    Nperw = gcd(Nperw, Nperw_ql)
                    if I0[0] == 0:
                        # Anti-periodicity is necessary false if there is a constant component
                        is_aper = False
                    else:
                        # Anti-periodicity is true if all non-zero components are odd multiple of periodicity
                        is_aper = is_aper and np_all(mod(I0 / Nperw_ql, 2) == 1)

                if Nperw == 1 and not is_aper:
                    # No need to further continue if there is no anti-periodicity
                    break

        # Multiply periodicity number by two in case of anti-periodicity
        Nperw = Nperw * 2 if is_aper else Nperw

        return int(Nperw), bool(is_aper)
    # -*- coding: utf-8 -*-
    from numpy import angle, exp, linspace, pi, sum, zeros
    from ....Methods.Machine.Winding import WindingError


    def comp_phasor_angle(self, Zs=None):
        """Compute the phasor angle of the winding phases related to the first slot

        Parameters
        ----------
        self : Winding
            A: Winding object
        Zs : int
            Number of Slot (Integer >0)

        Returns
        -------
        angle_vec: numpy.ndarray
            Phasor Angle Vector (qs)

        Raises
        ------

        """
        if Zs is None:
            if self.parent is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object."
                )

            if self.parent.slot is None:
                raise WindingError(
                    "ERROR: The Winding object must be in a Lamination object with Slot."
                )

            Zs = self.parent.slot.Zs

        assert Zs > 0, "Zs must be >0"
        assert Zs % 1 == 0, "Zs must be an integer"

        wind_mat = self.get_connection_mat(Zs)
        p = self.p
        qs = self.qs  # number of phases

        slot_ang = (
            linspace(0, Zs, num=Zs, endpoint=False) * 2 * pi / Zs * p
        )  # slot electrical angle
        phasor = exp(1j * slot_ang)  # slot voltage phasor

        angle_vec = zeros(qs)

        for phase in range(qs):
            wind_sum = sum(wind_mat[:, :, :, phase], (0, 1))
            phasor_sum = sum(wind_sum * phasor)
            angle_vec[phase] = angle(phasor_sum)

        return angle_vec
