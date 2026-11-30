    def select_SIPMSM_rules(self):
        """select step to have rules for motor SIPMSM

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        # step for stator
        self.select_LamSlotWind_rules(is_stator=True)

        # step for rotor
        is_stator = False
        self.select_magnet_rules(is_stator)
        self.select_lamination_rules(is_stator)
        self.select_skew_rules(is_stator)
    def select_WRSM_rules(self):
        """select step to have rules for motor WRSM

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        """
        # step for stator
        self.select_LamSlotWind_rules(is_stator=True)

        # step for rotor
        is_stator = False
        self.select_pole_rules(is_stator)
        self.select_lamination_rules(is_stator)
        self.select_winding_rules(is_stator)
        self.select_conductor_rules(is_stator)
        self.select_skew_rules(is_stator)
    def select_LamSlotWind_rules(self, is_stator):
        """select all steps related to lamination

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        is_stator : bool
            True lam is stator, False lam is rotor
        """

        self.select_slot_rules(is_stator)
        self.select_lamination_rules(is_stator)
        self.select_winding_rules(is_stator)
        self.select_conductor_rules(is_stator)
    from ....Classes.MachineIPMSM import MachineIPMSM
    from ....Classes.MachineSIPMSM import MachineSIPMSM
    from ....Classes.MachineSCIM import MachineSCIM
    from ....Classes.MachineWRSM import MachineWRSM


    def select_machine_rules(self):
        """select the correct machine to add rules
        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # selection machine type, with implementation in obj machine or in dict
        if self.is_P_to_other:
            self.convert_machine_to_other()
        else:
            self.convert_machine_to_P()
        # add machine rule. Independante of the machine type and of the conversion direction
        self.add_rule_machine_type()

        # selection motor_type
        if isinstance(self.machine, MachineSIPMSM):
            # particularity for SIPMSM with airgap, rule to change machine dimension
            self.select_SIPMSM_machine_dimension()
            self.select_SIPMSM_rules()

        elif isinstance(self.machine, MachineIPMSM):
            self.add_rule_machine_dimension()
            self.select_IPMSM_rules()

        elif isinstance(self.machine, MachineSCIM):
            self.add_rule_machine_dimension()
            self.select_SCIM_rules()

        elif isinstance(self.machine, MachineWRSM):
            self.add_rule_machine_dimension()
            self.select_WRSM_rules()

        else:
            raise NotImplementedError("machine is not implemented yet")

        self.select_material_rules("machine.shaft.mat_type")
        self.select_material_rules("machine.frame.mat_type")
