    def comp_torque_sync_rel(self):
        """Calculate synchronous and reluctant torque

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        qs: int
            Number of stator winding phase
        p: int
            Number of pole pairs

        Returns
        ------
        Tem_sync : float or ndarray
            Synchronous torque [N.m]
        Tem_rel : float or ndarray
            Reluctant torque [N.m]
        """

        machine = self.get_machine_from_parent()
        qs = machine.stator.winding.qs
        p = machine.get_pole_pair_number()

        Id = self.OP.get_Id_Iq()["Id"]
        Iq = self.OP.get_Id_Iq()["Iq"]
        Phid = self.Phid
        Phiq = self.Phiq

        if self.Phid_mag is None:
            # Recalculate dqh flux due to permanent magnets
            self.comp_Phidq_mag()

        Phid_mag = self.Phid_mag

        Tem_sync = qs * p * Phid_mag * Iq

        Tem_rel = qs * p * ((Phid - Phid_mag) * Iq - Phiq * Id)

        return Tem_sync, Tem_rel
    from numpy import array, pi
    import numpy.linalg as np_lin


    def solve(self):
        """Compute the parameters dict for the equivalent electrical circuit
        cf "Advanced Electrical Drives, analysis, modeling, control"
        Rik de doncker, Duco W.J. Pulle, Andre Veltman, Springer edition

                     <---                               --->
         -----R-----wsLqIq----              -----R-----wsLdId----
        |                     |            |                     |
        |                     |            |                    BEMF
        |                     |            |                     |
         ---------Id----------              ---------Iq----------

                 --->                               --->
                  Ud                                 Uq

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        ws = 2 * pi * self.OP.get_felec()

        out_dict = dict()

        if self.OP.get_Ud_Uq()["Ud"] is not None:
            # Voltage driven
            # Impedance matrix
            XR = array(
                [
                    [self.R1, -ws * self.Lq],
                    [ws * self.Ld, self.R1],
                ]
            )
            # Back emf array
            if self.Phid_mag is not None:
                XE = array([-ws * self.Phiq_mag, ws * self.Phid_mag])
            else:
                XE = array([0, 0])
            # Voltage array
            XU = array([self.OP.get_Ud_Uq()["Ud"], self.OP.get_Ud_Uq()["Uq"]])
            # Solve system to get current array
            XI = np_lin.solve(XR, XU - XE)

            # Store values in out_dict
            out_dict["Id"] = XI[0]
            out_dict["Iq"] = XI[1]
            out_dict["Ud"] = self.OP.get_Ud_Uq()["Ud"]
            out_dict["Uq"] = self.OP.get_Ud_Uq()["Uq"]

        elif self.OP.get_Id_Iq()["Id"] is not None:
            # Current Driven
            Ud = self.R1 * self.OP.get_Id_Iq()["Id"] - ws * self.Phiq
            Uq = self.R1 * self.OP.get_Id_Iq()["Iq"] + ws * self.Phid
            out_dict["Ud"] = Ud
            out_dict["Uq"] = Uq
            out_dict["Id"] = self.OP.get_Id_Iq()["Id"]
            out_dict["Iq"] = self.OP.get_Id_Iq()["Iq"]

        else:
            raise Exception("Cannot solve EEC if both voltage or current are not given")

        return out_dict
    import numpy as np

    from ....Classes.Data1D import Data1D
    from ....Classes.DataFreq import DataFreq
    from ....Functions.Electrical.dqh_transformation_freq import dqh2n_DataFreq


    def solve_PWM(self, output, is_dqh_freq=False, is_skin_effect_inductance=False):
        """Get stator current harmonics due to PWM harmonics
        TODO: validation with transient FEA simulation

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        output: Output
            An Output object
        is_dqh_freq: bool
            True to consider frequencies in dqh frame (generate resonances in current)
        is_skin_effect_inductance : bool
            True to include skin effect on inductance

        Returns
        ------
        Is_PWM : DataFreq
            Stator current harmonics as DataFreq
        """
        self.get_logger().info("Calculating PWM current harmonics")

        # Get fundamental frequency
        felec = self.OP.get_felec()

        # Get stator winding phase number
        qs = output.simu.machine.stator.winding.qs

        # Get PWM frequencies in abc frame
        freqs_n = output.elec.Us.get_axes("freqs")[0].values

        # Get stator voltage harmonics in dqh frame
        Us_PWM = output.elec.get_Us(is_dqh=True, is_harm_only=True, is_freq=True)
        result = Us_PWM.get_along("freqs", "phase")
        Udqh_val = result[Us_PWM.symbol]
        freqs_dqh = result["freqs"]

        # # Plot Us_n and U_dqh
        # output.elec.Us.plot_2D_Data("freqs", "phase[0]")
        # Us_PWM.plot_2D_Data("freqs=[0,200]", "phase[0]")

        # Filter Udqh_val zeros values
        Udqh_norm = np.linalg.norm(Udqh_val, axis=-1)
        Iamp = Udqh_norm > 1e-6 * Udqh_norm.max()
        freqs_dqh = freqs_dqh[Iamp]
        Udqh_val = Udqh_val[Iamp, :]

        # Init current harmonics matrix
        Idqh_val = np.zeros((freqs_dqh.size, qs), dtype=complex)

        if is_dqh_freq:
            # Take dqh frequency values
            fn_dqh = freqs_dqh
        else:
            # Look for frequency value in n frame for each frequency in dqh frame
            fn_dqh = np.zeros(freqs_dqh.size)
            fn_pos = freqs_dqh + felec
            fn_neg = freqs_dqh - felec
            for ii, (fpos, fneg) in enumerate(zip(fn_pos, fn_neg)):
                fn_ii = None
                jj = 0
                while fn_ii is None and jj < freqs_n.size:
                    if (
                        np.abs(fpos - freqs_n[jj]) < 1e-4
                        or np.abs(fneg - freqs_n[jj]) < 1e-4
                    ):
                        fn_ii = freqs_n[jj]
                    elif (
                        np.abs(fpos + freqs_n[jj]) < 1e-4
                        or np.abs(fneg + freqs_n[jj]) < 1e-4
                    ):
                        fn_ii = -freqs_n[jj]
                    else:
                        jj += 1
                if fn_ii is None:
                    raise Exception("Cannot map dqh frequency back to n frequency")
                else:
                    fn_dqh[ii] = fn_ii

            fn_dqh[np.abs(fn_dqh) < felec] = felec

        if self.type_skin_effect:
            CondS = output.simu.machine.stator.winding.conductor
            # Calculate skin effect coefficient on stator resistance
            Xkr_skinS = CondS.comp_skin_effect_resistance(
                freq=fn_dqh, T_op=self.Tsta, T_ref=20
            )
            if is_skin_effect_inductance:
                # Calculate skin effect coefficient on stator inductances
                Xke_skinS = CondS.comp_skin_effect_inductance(
                    freq=fn_dqh, T_op=self.Tsta, T_ref=20
                )
            else:
                Xke_skinS = 1
        else:
            Xkr_skinS, Xke_skinS = 1, 1

        # Calculate impedances to solve linear system for all frequencies
        # (from Wenli Liang thesis if is_dqh_freq=True but generate resonances in current harmonics at specific frequencies)
        we = int(is_dqh_freq) * 2 * np.pi * felec
        wh = 2 * np.pi * fn_dqh
        a = self.R1 * Xkr_skinS + 1j * wh * self.Ld * Xke_skinS
        b = -we * self.Lq * Xke_skinS
        c = we * self.Ld * Xke_skinS
        d = self.R1 * Xkr_skinS + 1j * wh * self.Lq * Xke_skinS
        det = a * d - c * b

        # Calculate current harmonics
        # Calculate Id
        Idqh_val[:, 0] = (d * Udqh_val[:, 0] - b * Udqh_val[:, 1]) / det
        # Calculate Iq
        Idqh_val[:, 1] = (-c * Udqh_val[:, 0] + a * Udqh_val[:, 1]) / det

        # Create frequency axis
        Freqs_PWM = Us_PWM.axes[0]

        norm_freq = dict()
        if Freqs_PWM.normalizations is not None and len(Freqs_PWM.normalizations) > 0:
            for key, val in Freqs_PWM.normalizations.items():
                norm_freq[key] = val.copy()

        Freqs = Data1D(
            name=Freqs_PWM.name,
            symbol=Freqs_PWM.symbol,
            unit=Freqs_PWM.unit,
            values=freqs_dqh,
            normalizations=norm_freq,
        )

        # Create DataFreq in DQH Frame
        Is_PWM_dqh = DataFreq(
            name="Stator current",
            unit="A",
            symbol="I_s",
            axes=[Freqs, Us_PWM.axes[1].copy()],
            values=Idqh_val,
        )

        # # Plot PWM current in dqh frame over frequency
        # Is_PWM_dqh.plot_2D_Data("freqs=[0,20000]", "phase[]")

        # Convert I_dqh spectrum back to stator frame
        Is_PWM_n = dqh2n_DataFreq(
            Is_PWM_dqh,
            n=qs,
            phase_dir=output.elec.phase_dir,
            current_dir=output.elec.current_dir,
            felec=output.elec.OP.felec,
            is_n_rms=False,
        )

        # Reduce current to original voltage frequencies
        Is_PWM_n = Is_PWM_n.get_data_along("freqs=" + str(freqs_n.tolist()), "phase")

        return Is_PWM_n
    def update_from_ref(self, LUT_ref):
        """Compute and set the parameter attributes of the EEC from a reference LUT:
        resistance, skin effect factors, inductance, fluxlinkage and back emf

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object
        LUT_ref : LUTdq
            a LUTdq object

        """

        if self.type_skin_effect:
            # Update skin effect
            self.comp_skin_effect()

        eec_ref = LUT_ref.get_eec()

        if eec_ref is None:
            eec_ref = type(self)()

        Tsta_ref, Trot_ref = eec_ref.Tsta, eec_ref.Trot
        Xkr_skinS_ref, Xke_skinS_ref = eec_ref.Xkr_skinS, eec_ref.Xke_skinS
        # Xkr_skinR_ref, Xke_skinR_ref = eec_ref.Xkr_skinR, eec_ref.Xke_skinR

        Idq_dict = self.OP.get_Id_Iq()
        Id = Idq_dict["Id"]
        Iq = Idq_dict["Iq"]

        # Update stator winding resistance
        if eec_ref.R1 is None:
            self.comp_R1()
        else:
            self.comp_R1(R1_ref=eec_ref.R1 / Xkr_skinS_ref, T_ref=Tsta_ref)

        # Update stator winding flux in open-circuit
        Phi_dqh_mag = LUT_ref.get_Phi_dqh_mag_mean()
        if Phi_dqh_mag is not None:
            self.Phid_mag = Phi_dqh_mag[0]
            self.Phiq_mag = Phi_dqh_mag[1]

        # Compute stator winding flux
        Phi_dqh = LUT_ref.interp_Phi_dqh(Id=Id, Iq=Iq)
        self.Phid = Phi_dqh[0]
        self.Phiq = Phi_dqh[1]

        # Compute stator winding inductance
        Ldqh = LUT_ref.get_L_dqh(Id=Id, Iq=Iq, Phi_dqh=Phi_dqh)
        if Ldqh is not None:
            self.Ld = Ldqh[0]
            self.Lq = Ldqh[1]
