    from .....Classes.SlotW63 import SlotW63
    from .....Classes.SlotW62 import SlotW62
    from .....Classes.SlotW29 import SlotW29


    def select_pole_rules(self, is_stator):
        """selects step to add rules for pole

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        if is_stator:
            raise KeyError("Those rules are for rotor slot only")

        if self.is_P_to_other:
            self.convert_pole_to_other()

        else:
            self.convert_pole_to_P()

        slot = self.machine.rotor.slot
        # add the correct rule depending on the pole
        if isinstance(slot, SlotW62):
            self.add_rule_salient_pole_slotW62()

        elif isinstance(slot, SlotW63):
            self.add_rule_parallel_tooth_slotW63()

        elif isinstance(slot, SlotW29):
            self.add_rule_parallel_slot_slotW29()

        self.select_material_rules("machine.rotor.slot.wedge_mat")
    from .....Classes.Skew import Skew


    def select_skew_rules(self, is_stator):
        """selects step to add rules for skew

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        if self.is_P_to_other:
            self.convert_skew_to_other()
        else:
            self.convert_skew_to_P()

        if isinstance(self.machine.rotor.skew, Skew):
            self.add_rule_skew()
    from .....Classes.SlotW11_2 import SlotW11_2
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW26 import SlotW26
    from .....Classes.SlotW30 import SlotW30


    def select_slot_rotor_rules(self, is_stator):
        """selects step to add rules for slot in rotor and converts slot

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """
        # In Pyleecan :
        #   Single set of slot
        #   Single type of slot
        # In Motor-Cad :
        #   Single set of slot
        #   Multiple type of slot (possibility to have 2 slot)

        # select slot type and add it to obj machine or in dict
        if self.is_P_to_other:
            self.convert_slot_rotor_to_other()
        else:
            self.convert_slot_rotor_to_P()

        slot = self.machine.rotor.slot
        # add the correct rule depending on the slot
        if isinstance(slot, SlotW11_2):
            self.add_rule_rotor_slotW11_2(is_stator)
        elif isinstance(slot, SlotW23):
            self.add_rule_rotor_slotW23(is_stator)
        elif isinstance(slot, SlotW26):
            self.add_rule_rotor_slotW26(is_stator)
        elif isinstance(slot, SlotW30):
            self.add_rule_rotor_slotW30(is_stator)

        self.select_material_rules("machine.rotor.slot.wedge_mat")
    from .....Classes.SlotW11 import SlotW11
    from .....Classes.SlotW14 import SlotW14
    from .....Classes.SlotW21 import SlotW21
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW29 import SlotW29
    from .....Classes.Material import Material


    def select_slot_rules(self, is_stator):
        """selects step to add rules for slot and converts slot

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        # In Pyleecan :
        #   Single set of slot
        #   Single type of slot
        # In Motor-Cad :
        #   Single set of slot
        #   Single type of slot

        # select slot type and add it to obj machine or in dict
        if self.is_P_to_other:
            self.convert_slot_to_other()
        else:
            self.convert_slot_to_P()

        slot = self.machine.stator.slot
        # add the correct rule depending on the slot
        if isinstance(slot, SlotW11):
            self.add_rule_slotW11(is_stator)
        elif isinstance(slot, SlotW14):
            self.add_rule_slotW14(is_stator)
        elif isinstance(slot, SlotW21):
            self.add_rule_slotW21(is_stator)
        elif isinstance(slot, SlotW23):
            self.add_rule_slotW23(is_stator)
        elif isinstance(slot, SlotW29):
            self.add_rule_slotW29(is_stator)

        if isinstance(self.machine.stator.slot.wedge_mat, Material):
            self.select_material_rules("machine.stator.slot.wedge_mat")
    from .....Classes.MachineWRSM import MachineWRSM


    def select_winding_rules(self, is_stator):
        """select step to add rules for winding

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor
        """

        if isinstance(self.machine, MachineWRSM) and not is_stator:
            # WRSM has particular winding
            self.machine.rotor.winding.qs = 1
            self.machine.rotor.winding.Nlayer = 2
            self.machine.rotor.winding.is_change_layer = False
            self.machine.rotor.winding.coil_pitch = 1
            self.machine.rotor.winding.Ntcoil = 1
        else:
            self.add_rule_winding(is_stator)
