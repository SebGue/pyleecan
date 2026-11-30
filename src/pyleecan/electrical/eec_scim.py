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
