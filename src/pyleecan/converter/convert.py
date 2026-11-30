    def select_bar_rules(self, is_stator):
        """selects step to add bar rules

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        self.add_rule_rotor_bar(is_stator)

        self.get_logger().error(
            "Approximation for rotor bar conversion. In pyleecan Rotor bar is centered on the slot contrary to MC Rotor bar could be more flexible"
        )

        self.select_material_rules("machine.rotor.ring_mat")
    from .....Classes.CondType12 import CondType12
    from .....Classes.CondType11 import CondType11


    def select_conductor_rules(self, is_stator):
        """selects step to add rules for conductor

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor

        """

        # select slot type and add it to obj machine or in dict
        if self.is_P_to_other:
            self.convert_conductor_to_other(is_stator)
        else:
            self.convert_conductor_to_P(is_stator)

        if is_stator:
            conductor = self.machine.stator.winding.conductor
        else:
            conductor = self.machine.rotor.winding.conductor

        # add the correct rule depending on the rotor
        if isinstance(conductor, CondType12):
            self.add_rule_condtype12(is_stator)

        elif isinstance(conductor, CondType11):
            self.add_rule_condtype11(is_stator)

        else:
            raise TypeError("Error type of conductor doesn't exist")

        if is_stator:
            self.select_material_rules("machine.stator.winding.conductor.cond_mat")
            self.get_logger().info("Insulator material, Not Implemented")
            # self.select_material_rules("machine.stator.winding.conductor.ins_mat")

        else:
            self.select_material_rules("machine.rotor.winding.conductor.cond_mat")
            # self.select_material_rules("machine.rotor.winding.conductor.ins_mat")
            self.get_logger().info("Insulator material, Not Implemented")
    from .....Classes.VentilationCirc import VentilationCirc
    from .....Classes.VentilationPolar import VentilationPolar
    from .....Classes.VentilationTrap import VentilationTrap


    def select_duct_rules(self, is_stator):
        """selects step to add rules for duct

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
        #   Multi set of notch
        #   Single type of notch

        # selection of number and add in machine
        if self.is_P_to_other:
            self.convert_duct_to_other(is_stator)
        else:
            self.convert_duct_to_P(is_stator)

        if is_stator:
            axial_vent = self.machine.stator.axial_vent
        else:
            axial_vent = self.machine.rotor.axial_vent

        # add rules based on the number of duct in the machine
        duct_id = 0
        for duct in axial_vent:
            if not isinstance(duct, axial_vent[0].__class__):
                continue

            if isinstance(duct, VentilationCirc):
                self.add_rule_ventilationCirc(is_stator, duct_id)

            elif isinstance(duct, VentilationPolar):
                self.add_rule_ventilationPolar(is_stator, duct_id)

            elif isinstance(duct, VentilationTrap):
                self.add_rule_ventilationTrap(is_stator, duct_id)

            duct_id += 1
    from .....Classes.HoleM52 import HoleM52
    from .....Classes.HoleM57 import HoleM57
    from .....Classes.HoleM60 import HoleM60
    from .....Classes.HoleM61 import HoleM61
    from .....Classes.HoleM62 import HoleM62
    from .....Classes.HoleM63 import HoleM63


    def select_hole_rules(self, is_stator):
        """selects step to add rules for hole and adds hole into obj machine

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
        #   Multi set of notch  (Only for some type)
        #   Single type of notch

        if is_stator:
            raise ValueError("Hole are just in rotor")

        if self.is_P_to_other:
            self.convert_hole_to_other()
        else:
            self.convert_hole_to_P()

        # Number of magnet in Hole
        dict_nb_magnet = {
            "HoleM52": 1,
            "HoleM57": 2,
            "HoleM60": 2,
            "HoleM61": 4,
            "HoleM62": 1,
            "HoleM63": 1,
        }

        # The counter solve the case where self.machine.rotor.hole = [HoleM62, HoleM57, HoleM62]
        hole_id = 0
        for hole in self.machine.rotor.hole:
            # Ensure that all the added rules are for the same slot type
            if not isinstance(hole, self.machine.rotor.hole[0].__class__):
                continue

            number_magnet = dict_nb_magnet[self.machine.rotor.hole[0].__class__.__name__]

            # add the correct rule depending on the hole
            if isinstance(hole, HoleM62):
                self.add_rule_holeM62(hole_id)

            elif isinstance(hole, HoleM63):
                self.add_rule_holeM63(hole_id)

            elif isinstance(hole, HoleM61):
                self.add_rule_holeM61(hole_id)

            elif isinstance(hole, HoleM52):
                self.add_rule_holeM52(hole_id)

            elif isinstance(hole, HoleM57):
                self.add_rule_holeM57(hole_id)

            elif isinstance(hole, HoleM60):
                self.add_rule_holeM60(hole_id)

            for number in range(number_magnet):
                self.select_material_rules(
                    f"machine.rotor.hole[{hole_id}].magnet_{number}.mat_type"
                )

                # set type_magnetization at parallel (type_magnetization = 1)
                path = f"self.machine.rotor.hole[{hole_id}].magnet_{number}"
                setattr(
                    eval(path),
                    "type_magnetization",
                    1,
                )

            hole_id += 1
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
