    def select_lamination_rules(self, is_stator):
        """selects step to add rules for lamination

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        self.add_rule_lamination(is_stator)
        self.select_duct_rules(is_stator)
        self.select_notch_rules(is_stator)

        if is_stator:
            self.select_material_rules("machine.stator.mat_type")
        else:
            self.select_material_rules("machine.rotor.mat_type")
    from .....Classes.SlotM11 import SlotM11
    from .....Classes.SlotM12 import SlotM12
    from .....Classes.SlotM13 import SlotM13
    from .....Classes.SlotM14 import SlotM14
    from .....Classes.SlotM15 import SlotM15
    from .....Classes.SlotM16 import SlotM16


    def select_magnet_rules(self, is_stator):
        """select step to add rules for magnet and convert the magnet

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        # In Pyleecan :
        #   Multiple set of notch
        #   Multiple type of notch
        # In Motor-Cad :
        #   Single set of notch
        #   Single type of notch

        # set the machine or dict with the corect conversion of magnet
        if self.is_P_to_other:
            self.convert_magnet_to_other()

        else:
            self.convert_magnet_to_P()

        # add the correct rule depending on the hole

        if isinstance(self.machine.rotor.slot, SlotM11):
            self.add_rule_slotM11()

        elif isinstance(self.machine.rotor.slot, SlotM12):
            self.add_rule_slotM12()

        elif isinstance(self.machine.rotor.slot, SlotM13):
            self.add_rule_slotM13()

        elif isinstance(self.machine.rotor.slot, SlotM14):
            self.add_rule_slotM14()

        elif isinstance(self.machine.rotor.slot, SlotM15):
            self.add_rule_slotM15()

        elif isinstance(self.machine.rotor.slot, SlotM16):
            self.add_rule_slotM16()

        self.select_material_rules("machine.rotor.magnet.mat_type")
    def select_material_rules(self, path_P):
        """selects rules for material

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        if self.is_P_to_other:
            type_material = self.convert_material_to_other(path_P)
        else:
            type_material = self.convert_material_to_P(path_P)

        if type_material != "":
            self.add_rule_material(path_P, type_material)
            self.add_rule_material_magnetics(path_P, type_material)
    from .....Classes.SlotM19 import SlotM19


    def select_notch_rules(self, is_stator):
        """selects step to add rules for notch

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor
        """
        # In Pyleecan :
        #   Multiple set of notch
        #   Multiple type of notch
        # In Motor-Cad :
        #   Single set of notch
        #   Single type of notch

        # selection of number and add in machine
        if self.is_P_to_other:
            self.convert_notch_to_other(is_stator)
        else:
            self.convert_notch_to_P(is_stator)

        if is_stator:
            notch = self.machine.stator.notch
        else:
            notch = self.machine.rotor.notch

        # add rules based on the number of notch in the machine
        for nb_notch, notch in enumerate(notch):
            if isinstance(notch.notch_shape, SlotM19):
                self.add_rule_notch_slotM19(is_stator, nb_notch)
            else:
                self.get_logger().error("Only rules for slotM19 are defined")
