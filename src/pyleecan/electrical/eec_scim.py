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
