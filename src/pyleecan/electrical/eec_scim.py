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
