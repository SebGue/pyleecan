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
