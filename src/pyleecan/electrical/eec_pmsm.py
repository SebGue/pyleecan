    def comp_Lq(self):
        """Compute and set the stator winding inductance along q-axis for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """

        Iq = self.OP.get_Id_Iq()["Iq"]
        if Iq not in [None, 0]:
            if self.Phiq is None:
                self.comp_Phidq()
            if self.Phiq_mag is None:
                self.comp_Phidq_mag()
            self.Lq = (self.Phiq - self.Phiq_mag) / Iq
        else:
            self.Lq = None
    def comp_parameters(self):
        """Compute and set the parameter attributes of the EEC that are not set:
        resistance, skin effect factors, inductance, fluxlinkage and back emf

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """

        # Check that OP and temperature are set
        assert self.OP is not None
        assert self.Tsta is not None

        if self.type_skin_effect:
            # Update skin effect
            self.comp_skin_effect()

        # Compute stator winding resistance
        if self.R1 is None:
            self.comp_R1()

        # Compute stator winding flux in open-circuit
        if self.Phid_mag is None or self.Phiq_mag is None:
            self.comp_Phidq_mag()

        # Compute stator winding flux
        if self.Phid is None or self.Phiq is None:
            self.comp_Phidq()

        # Compute stator winding inductance along d-axis
        if self.Ld is None:
            self.comp_Ld()

        # Compute stator winding inductance along q-axis
        if self.Lq is None:
            self.comp_Lq()
    def comp_Phidq(self):
        """Compute and set the stator winding flux for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """
        Phid, Phiq = None, None
        Idq_dict = self.OP.get_Id_Iq()

        if Idq_dict["Id"] is not None and Idq_dict["Iq"] is not None:
            if self.Ld is not None and self.Phid_mag is not None:
                # Calculate Phid from available data
                Phid = self.Ld * Idq_dict["Id"] + self.Phid_mag

            if self.Lq is not None and self.Phiq_mag is not None:
                # Calculate Phiq from available data
                Phiq = self.Lq * Idq_dict["Iq"] + self.Phiq_mag

            if Phid is None or Phiq is None:
                # Calculate Phid and Phiq for the given Id/Iq
                Phi_dqh_mean = self.comp_fluxlinkage(OP=self.OP)[0]

            if Phid is None:
                Phid = Phi_dqh_mean[0]  # * self.Xke_skinS

            if Phiq is None:
                Phiq = Phi_dqh_mean[1]  # * self.Xke_skinS

        self.Phid = Phid
        self.Phiq = Phiq
    def comp_Phidq_mag(self):
        """Compute and set the stator winding flux in open-circuit for the EEC

        Parameters
        ----------
        self : EEC_PMSM
            an EEC_PMSM object

        """
        OP_oc = self.OP.copy()
        OP_oc.Id_ref = 0
        OP_oc.Iq_ref = 0

        Phi_dqh_mag_mean = self.comp_fluxlinkage(OP=OP_oc)[0]

        self.Phid_mag = float(Phi_dqh_mag_mean[0])
        self.Phiq_mag = float(Phi_dqh_mag_mean[1])
