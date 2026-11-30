    from numpy import zeros, sqrt, isnan

    from ....Functions.Electrical.dqh_transformation import n2abc
    from ....Functions.labels import STATOR_LAB, ROTOR_LAB


    def _comp_flux_mean(self, out):
        """Calculate magnetizing flux (not used)

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        out: Output
            An Output object

        Returns
        ------
        Phi_s : float
            Stator flux linkage [Wb]
        Phi_r : float
            Rotor flux linkage [Wb]
        """

        # TODO add fix for single time value
        # TODO add option to calculate RMS instead of mean fluxlinkage

        # some readability
        logger = self.get_logger()
        machine = out.simu.machine
        p = machine.rotor.winding.p
        qsr = machine.rotor.winding.qs
        sym, is_anti_per = machine.comp_periodicity_spatial()

        # get the fluxlinkages
        Phi = out.mag.Phi_wind[ROTOR_LAB + "-0"].get_along("time", "phase")["Phi_{wind}"]

        # reconstruct fluxlinkage in case of (anti) periodicity
        if out.simu.mag.is_periodicity_a:
            # reconstruct anti periodicity
            if is_anti_per:
                qsr_eff = qsr // (sym * (1 + is_anti_per))
                for ii in range(qsr_eff):
                    if not all(isnan(Phi[:, ii + qsr_eff]).tolist()):
                        logger.warning(
                            f"{type(self).__name__}: "
                            + f"Rotor fluxlinkage of bar {ii + qsr_eff} will be overridden."
                        )
                    Phi[:, ii + qsr_eff] = -Phi[:, ii]
            # reconstruct periodicity
            if sym != 1:
                qsr_eff = qsr // sym
                if not all(isnan(Phi[:, qsr_eff:]).tolist()):
                    logger.warning(
                        f"{type(self).__name__}: "
                        + f"Rotor fluxlinkage of bar "
                        + "starting with {qsr_eff} will be overridden."
                    )
                for ii in range(sym - 1):
                    id0 = qsr_eff * (ii + 1)
                    id1 = qsr_eff * (ii + 2)
                    Phi[:, id0:id1] = Phi[:, :qsr_eff]

            # rescale
            Phi = Phi / (sym * (1 + is_anti_per))

        # compute mean value of periodic bar flux linkage
        Phi_ab = zeros([Phi.shape[0], 2])
        if (qsr % p) == 0:
            qsr_per_pole = qsr // p
            for ii in range(p):
                id0 = qsr_per_pole * ii
                id1 = qsr_per_pole * (ii + 1)
                Phi_ab += n2abc(Phi[:, id0:id1], n=qsr_per_pole) / p
        else:
            logger.warning(f"{type(self).__name__}: " + "Not Implemented Yet")

        # compute rotor and stator flux linkage
        Phi_r = abs(Phi_ab[:, 0] + 1j * Phi_ab[:, 1]).mean() / sqrt(2)
        Phi_ab = n2abc(
            out.mag.Phi_wind[STATOR_LAB + "-0"].get_along("time", "phase")["Phi_{wind}"]
        )
        Phi_s = abs(Phi_ab[:, 0] + 1j * Phi_ab[:, 1]).mean() / sqrt(2)

        return Phi_s, Phi_r
    from numpy import zeros, sqrt, tile
    from multiprocessing import cpu_count

    from ....Classes.ImportGenVectLin import ImportGenVectLin
    from ....Classes.ImportMatrixVal import ImportMatrixVal

    from ....Functions.Electrical.dqh_transformation import abc2n

    from ....Functions.Load.import_class import import_class


    def _comp_Lm_FEA(self, machine, K21Z, Xke_skinS):
        """Calculate magnetizing flux (not used)

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        machine: Machine
            A Machine object
        K21Z: float
            Stator to rotor impedance ratio
        Xke_skinS: float
            Skin effect on stator inductance

        Returns
        ------
        Phi_s : float
            Stator magnetizing flux [Wb]
        I_m : float
            Stator magnetizing current [A]
        """

        Simu1 = import_class("pyleecan.Classes", "Simu1")
        InputCurrent = import_class("pyleecan.Classes", "InputCurrent")
        MagFEMM = import_class("pyleecan.Classes", "MagFEMM")

        p = machine.get_pole_pair_number()

        qsr = machine.rotor.winding.Zs

        par = self.parameters

        # setup a MagFEMM simulation to get the parameters
        # TODO maybe use IndMagFEMM or FluxlinkageFEMM
        #      but for now they are not suitable so I utilize 'normal' MagFEMM simu

        # set frequency, time and number of revolutions
        # TODO what will be the best settings to get a good average with min. samples
        if self.N0 is None and self.felec is None:
            N0 = 50 * 60 / p
            felec = 50
        elif self.N0 is None and self.felec is not None:
            N0 = self.felec * 60 / p
        elif self.N0 is not None and self.felec is None:
            N0 = self.N0
            felec = N0 / 60 * p
        else:
            N0 = self.N0
            felec = self.felec

        Nrev = self.Nrev

        T = Nrev / (N0 / 60)
        Ir = ImportMatrixVal(value=zeros((self.Nt_tot, qsr)))
        time = ImportGenVectLin(start=0, stop=T, num=self.Nt_tot, endpoint=False)

        # TODO estimate magnetizing current if self.I == None
        # TODO compute magnetizing curve as function of I

        # setup the simu object
        simu = Simu1(name="EEC_comp_parameter", machine=machine.copy())
        # Definition of the enforced output of the electrical module
        simu.input = InputCurrent(
            Is=None,
            Id_ref=self.I,
            Iq_ref=0,
            Ir=Ir,  # zero current for the rotor
            N0=N0,
            time=time,
            felec=felec,
        )

        # Definition of the magnetic simulation (no symmetry)
        nb_worker = self.nb_worker if self.nb_worker else cpu_count()

        simu.mag = MagFEMM(
            type_BH_stator=0,
            type_BH_rotor=0,
            is_periodicity_a=self.is_periodicity_a,
            is_periodicity_t=False,
            Kgeo_fineness=0.5,
            Kmesh_fineness=0.5,
            nb_worker=nb_worker,
        )
        simu.force = None
        simu.struct = None

        # --- compute the main inductance and stator stray inductance ---
        # set output and run first simulation
        out = simu.run()

        # compute average rotor and stator fluxlinkage
        # TODO check wind_mat that the i-th bars is in the i-th slots
        Phi_s, Phi_r = self._comp_flux_mean(out)

        par["Lm"] = (Phi_r * K21Z * qsr / 3) / self.I
        L1 = (Phi_s - (Phi_r * K21Z * qsr / 3)) / self.I
        par["L1"] = L1 * Xke_skinS

        # set current values
        Ir_ = zeros([self.Nt_tot, 2])
        Ir_[:, 0] = self.I * K21Z * sqrt(2)
        Ir = abc2n(Ir_, n=qsr // p)  # TODO no rotation for now

        Ir = ImportMatrixVal(value=tile(Ir, (1, p)))

        simu.input.Is = None
        simu.input.Id_ref = 0
        simu.input.Iq_ref = 0
        simu.input.Ir = Ir

        out2 = simu.run()

        # compute average rotor and stator fluxlinkage
        # TODO check wind_mat that the i-th bars is in the i-th slots
        Phi_s, Phi_r = self._comp_flux_mean(out2)
        K21Z = par["K21Z"]
        I_m = self.I
        Lm = Phi_s / I_m
        L2 = ((Phi_r * K21Z * qsr / 3) - Phi_s) / self.I

        return Phi_s, I_m
    def clear_parameters(self):
        """Clear all the parameters of an EEC_SCIM

        Parameters
        ----------
        self : EEC_SCIM
            An EEC_SCIM object
        """

        self.R1 = None
        self.R2 = None
        self.L1 = None
        self.L2 = None
        self.K21Z = None
        self.K21I = None
        self.Lm_table = None
        self.Im_table = None
        self.Xkr_skinS, self.Xke_skinS = 1, 1
        self.Xkr_skinR, self.Xke_skinR = 1, 1
    def comp_joule_losses(self, out_dict, machine):
        """Compute the electrical Joule losses

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in comp_parameters of EEC
        machine : Machine
            a Machine object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        # TODO utilize loss models instead here
        # compute stator joule losses
        qs = machine.stator.winding.qs

        P_joule_s = qs * self.R1 * abs(self.I1) ** 2
        P_joule_r = qs * self.R2 * abs(self.I2) ** 2

        out_dict["Pj_losses"] = P_joule_s + P_joule_r

        return out_dict
    def comp_K21(self):
        """Compute and set winding transformation ratios

        Parameters
        ----------
        self : EEC_SCIM
            An EEC_SCIM objects
        """

        machine = self.get_machine_from_parent()
        Zr = machine.rotor.slot.Zs
        qs = machine.stator.winding.qs
        # change from rotor frame to stator frame
        xi = machine.stator.winding.comp_winding_factor()
        Ntspc = machine.stator.winding.comp_Ntsp()

        # winding transformation ratios
        K21 = (xi[0] * Ntspc) / (1 * 0.5)  # (xi1[0] * Ntspc1) / (xi2[0] * Ntspc2)  for DFIM
        # transformation ratio from secondary (2, rotor) to primary (1, stator) for impedance in SCIM case
        self.K21Z = (qs / Zr) * K21**2
        # transformation ratio from secondary (2, rotor) to primary (1, stator) for current  in SCIM case
        self.K21I = (qs / Zr) * K21
    def comp_L1(self, L1_ref=None):
        """Compute and set the Stator phase inductance for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        L1_ref : float
            reference inductance

        """

        if L1_ref is None:
            raise Exception("L1 parameter for EEC_SCIM must be enforced !")
            if self.type_comp_Lr == 1:
                # analytic calculation
                # L10 = machine.stator.slot.comp_inductance_leakage_ANL() #TODO
                pass
            else:
                # FEA calculation
                # L1 = machine.rotor.slot.comp_inductance_leakage_FEA() #TODO
                pass

        self.L1 = L1_ref * self.Xke_skinS
    def comp_L2(self, L2_ref=None):
        """Compute and set the Rotor phase inductance for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        L2_ref : float
            reference inductance

        """

        if L2_ref is None:
            raise Exception("L2 parameter for EEC_SCIM must be enforced !")
            if self.type_comp_Lr == 1:
                # analytic calculation
                # L2 = machine.rotor.slot.comp_inductance_leakage_ANL() #TODO
                pass
            else:
                # FEA calculation
                # L2 = machine.rotor.slot.comp_inductance_leakage_FEA() #TODO
                pass

        self.L2 = L2_ref * self.Xke_skinR
    from numpy import exp


    def comp_parameters(self):
        """Compute and set the parameter attributes of the equivalent electrical circuit:
        resistance, skin effect factors and inductance according to OP/T

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        machine : Machine
            a Machine object
        OP : OP
            an OP object
        Tsta : float
            Average stator temperature
        Trot : float
            Average rotor temperature
        """

        # Check that OP and temperature are set
        assert self.OP is not None
        assert self.Tsta is not None
        assert self.Trot is not None

        if self.type_skin_effect:
            # Update skin effect
            self.comp_skin_effect()

        # Compute winding transformation ratios
        if self.K21I is None:
            self.comp_K21()

        # Compute stator winding resistance
        if self.R1 is None:
            self.comp_R1()

        # Compute stator winding inductance
        if self.L1 is None:
            self.comp_L1()

        # Iron loss resistance
        if self.Rfe is None:
            self.Rfe = 1e12  # TODO calculate (or estimate at least)

        # Compute rotor winding resistance
        if self.R2 is None:
            self.comp_R2()

        # Compute rotor winding inductance
        if self.L2 is None:
            self.comp_L2()

        # check if inductances have to be calculated
        if self.Lm_table is None or self.Im_table is None:
            raise Exception("Lm_table and Im_table must be enforced for EEC_SCIM")
