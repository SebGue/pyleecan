    def comp_R2(self, R2_ref=None, T_ref=None):
        """Compute and set the rotor phase resistance for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        R2_ref : float
            reference resistance
        T_ref : float
            reference temperature

        """

        if R2_ref is None:
            # Compute at correct temperature
            machine = self.get_machine_from_parent()
            R2_ref = machine.rotor.comp_resistance_wind(T=self.Trot)
            # putting resistance on stator side in EEC
            if self.K21Z is None:
                self.comp_K21()
            R2_ref = R2_ref * self.K21Z
        elif T_ref is None:
            # Assume that the reference match EEC temperature (should not happend)
            pass
        else:  # Adpat the temperature
            # Get rotor conductor
            machine = self.get_machine_from_parent()
            CondR = machine.rotor.winding.conductor

            # Compute temperature effect on stator side
            Tfact2 = CondR.comp_temperature_effect(T_op=self.Trot, T_ref=T_ref)
            R2_ref = R2_ref * Tfact2
        # Stator resistance
        self.R2 = R2_ref * self.Xkr_skinR
    def comp_skin_effect(self):
        """Compute and set the skin effect factors (update value in object)

        Parameters
        ----------
        self : EEC_SCIM
            An EEC_SCIM objects
        """

        assert self.OP is not None
        assert self.Tsta is not None
        assert self.Trot is not None
        machine = self.get_machine_from_parent()
        CondS = machine.stator.winding.conductor
        CondR = machine.rotor.winding.conductor
        felec = self.OP.get_felec()
        slip = self.OP.get_slip()

        # compute skin_effect on stator side
        self.Xkr_skinS = CondS.comp_skin_effect_resistance(
            freq=felec, T_op=self.Tsta, T_ref=20
        )

        self.Xke_skinS = CondS.comp_skin_effect_inductance(
            freq=felec, T_op=self.Tsta, T_ref=20
        )

        # compute skin_effect on rotor side
        if felec * slip != 0:
            self.Xkr_skinR = CondR.comp_skin_effect_resistance(
                freq=felec * slip, T_op=self.Trot, T_ref=20
            )

            self.Xke_skinR = CondR.comp_skin_effect_inductance(
                freq=felec * slip, T_op=self.Trot, T_ref=20
            )
        else:
            self.Xkr_skinR, self.Xke_skinR = 1, 1
    from numpy import sqrt, where


    def solve(self):
        """Solve the equivalent electrical circuit of SCIM

                      --->                     ---->
         -----Rs------XsIs---- --- -----Rr'----XrIr----
        |                     |   |                       |
        |                     Rfe Xm                      Rr*(s-1)/s
        |                     |   |                       |
         ---------Is---------- --- ---------Ir------------

                 --->
                  Us

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object

        Returns
        ----------
        out_dict: dict
            Output dict containing EEC values
        """

        Lm_table = self.Lm_table
        Im_table = self.Im_table

        # solving elementary system, initial start with unsaturated inductance
        i_start = where(Im_table > 0)[0][0]
        self.Lm = Lm_table[i_start]
        delta_Lm = self.solve_elementary()
        if Lm_table.size > 1:
            # iteration until convergence is reached, and max number of iterations on EEC
            delta_Lm_max = 1e-6
            Nmax = 20
            niter_Lm = 1
            while abs(delta_Lm) > delta_Lm_max and niter_Lm < Nmax:
                delta_Lm = self.solve_elementary()
                niter_Lm = niter_Lm + 1

        out_dict = dict()

        # remove Lm and Im (still in simulation.elec.eec)
        self.Lm_table = None
        self.Im_table = None

        out_dict["Ud"] = self.U1.real
        out_dict["Uq"] = self.U1.imag
        out_dict["Id"] = self.I1.real
        out_dict["Iq"] = self.I1.imag
        out_dict["Ir"] = self.I2 * self.K21I * sqrt(2)

        return out_dict
    from numpy import pi, interp, inf, exp
    import scipy.interpolate as scp_int


    def solve_elementary(self):
        """Solve the EEC, set the resulting currents and voltages and update the
        magnetizing inductance.

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object

        Returns
        ----------
        delta_Lm: float
            convergence criterion for magnetizing inductance calculation,
            i.e. relative difference between the recalculated magnetizing inductance
            and the current magnetizing inductance
        """

        felec = self.OP.get_felec()
        slip = self.OP.get_slip()
        ws = 2 * pi * felec

        Xm = ws * self.Lm
        X1 = ws * self.L1
        X2 = ws * self.L2
        Zm = 1j * Xm
        # magnetizing branch impedance, including iron loss resistance
        Zmf = 1 / (1 / Zm + 1 / self.Rfe)

        # rotor impedance
        if slip == 0:
            Z2 = inf
        else:
            Z2 = 1j * X2 + self.R2 / slip

        # stator impedance
        Z1 = 1j * X1 + self.R1

        # total impedance
        Ztot = Z1 + 1 / (1 / Zmf + 1 / Z2)

        U_dict, I_dict = self.OP.get_U0_UPhi0(), self.OP.get_I0_Phi0()
        if U_dict["U0"] is not None:  # Voltage driven
            UPhi0_ref = 0 if U_dict["UPhi0"] is None else U_dict["UPhi0"]
            U1 = U_dict["U0"] * exp(1j * UPhi0_ref)
            I1 = (U1 + 1j * 0) / Ztot
            E = U1 - Z1 * I1
            Im = E / Zm
        elif I_dict["I0"] is not None:  # Current driven
            IPhi0_ref = 0 if I_dict["Phi0"] is None else I_dict["Phi0"]
            I1 = I_dict["I0"] * exp(1j * IPhi0_ref)
            Im = I1 / (1 + Zm / Z2 + Zm / self.Rfe)
            E = Zm * Im
            U1 = E + Z1 * I1
        else:
            raise Exception("Either U0_ref or I0_ref must be set to solve EEC_SCIM")

        If = E / self.Rfe
        I2 = I1 - (Im + If)

        # recalculating magnetizing inductance
        # linear interpolation with linear extrapolation if Im is outside Im_table
        Lm1 = scp_int.interp1d(
            self.Im_table, self.Lm_table, kind="linear", fill_value="extrapolate"
        )(abs(Im))
        # linear interpolation with nearest extrapolation if Im is outside Im_table
        Lm2 = interp(abs(Im), self.Im_table, self.Lm_table)
        # magnetizing inductance is the average of both to simulate the saturation increase
        Lm = 0.5 * (Lm1 + Lm2)

        # calculation of non linearity effect (should be ->0 when Lm(Im)=self.Lm"])
        delta_Lm = abs((Lm - self.Lm) / self.Lm)

        # Update eec parameters
        self.I1 = I1
        self.I2 = I2
        self.Im = Im
        self.If = If
        self.U1 = U1
        self.U2 = E
        self.Lm = Lm

        return delta_Lm
    def update_from_ref(self, LUT_ref):
        """Update the equivalent circuit according to the LUT

        Parameters
        ----------
        self : EEC_SCIM
            an EEC_SCIM object
        LUT_ref : LUTslip
            reference LUTslip object
        """

        # Update skin effect to OP/T
        if self.type_skin_effect:
            self.comp_skin_effect()

        # Calculate transformation coefficients
        self.comp_K21()

        eec_ref = LUT_ref.get_eec()
        Tsta_ref, Trot_ref = eec_ref.Tsta, eec_ref.Trot
        Xkr_skinS_ref, Xke_skinS_ref = eec_ref.Xkr_skinS, eec_ref.Xke_skinS
        Xkr_skinR_ref, Xke_skinR_ref = eec_ref.Xkr_skinR, eec_ref.Xke_skinS

        # Compute stator winding resistance
        if eec_ref.R1 is None:
            self.comp_R1()
        else:
            self.comp_R1(R1_ref=eec_ref.R1 / Xkr_skinS_ref, T_ref=Tsta_ref)

        # Compute stator winding inductance
        if eec_ref.L1 is None:
            self.comp_L1()
        else:
            self.comp_L1(L1_ref=eec_ref.L1 / Xke_skinS_ref)

        # Iron loss resistance
        if self.Rfe is None:
            self.Rfe = 1e12  # TODO calculate (or estimate at least)

        # Compute rotor winding resistance
        if eec_ref.R2 is None:
            self.comp_R2()
        else:
            self.comp_R2(R2_ref=eec_ref.R2 / Xkr_skinR_ref, T_ref=Trot_ref)

        # Compute rotor winding inductance
        if eec_ref.L2 is None:
            self.comp_L2()
        else:
            self.comp_L2(L2_ref=eec_ref.L2 / Xke_skinR_ref)

        # Get Im/Lm tables from LUT
        if eec_ref.Lm_table is None or eec_ref.Im_table is None:
            raise Exception("LUT must contains Lm/Im tables to solve EEC_SCIM")
        self.Lm_table = eec_ref.Lm_table / Xke_skinS_ref * self.Xke_skinS
        self.Im_table = eec_ref.Im_table
