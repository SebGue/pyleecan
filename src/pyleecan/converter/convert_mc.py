    from .....Classes.SlotM11 import SlotM11
    from .....Classes.SlotM12 import SlotM12
    from .....Classes.SlotM13 import SlotM13
    from .....Classes.SlotM15 import SlotM15
    from .....Classes.SlotM16 import SlotM16
    from pyleecan.Classes.SlotM16 import SlotM16


    def convert_magnet_to_other(self):
        """Selects correct magnet and implements it in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        # conversion to Motor-CAD
        slot = self.machine.rotor.slot
        magnet_type = type(slot).__name__

        # selection type of Slot
        if isinstance(slot, SlotM11) and self.machine.rotor.slot.H0 == 0:
            if slot.H0 == 0:
                # magnet is on surface of rotor
                name_slot = "Surface_Radial"
            else:
                name_slot = "Inset_Radial"

        elif isinstance(slot, SlotM15):
            if slot.H0 == 0:
                # magnet is on surface of rotor
                name_slot = "Surface_Parallel"
            else:
                name_slot = "Inset_Parallel"

        elif isinstance(slot, SlotM12):
            name_slot = "Inset_Breadleaof"

        elif isinstance(slot, SlotM13):
            name_slot = "Surface_Breadleaof"

        elif isinstance(slot, SlotM16):
            name_slot = "Spoke"

        else:
            raise NotImplementedError(
                f"Type of magnet {magnet_type} has not equivalent or has not been implementated"
            )

        # writting magnet type in other_dict
        if "[Design_Options]" not in self.other_dict:
            self.other_dict["[Design_Options]"] = {"BPM_Rotor": name_slot}
        else:
            self.other_dict["[Design_Options]"]["BPM_Rotor"] = name_slot

        self.get_logger().info(f"Conversion {magnet_type} into {name_slot}")
    def convert_material_to_other(self, is_stator, name):
        """Selects correct material and implements it in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        return
    from .....Classes.SlotM19 import SlotM19


    def convert_notch_to_other(self, is_stator):
        """selection step to add rules for notch

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor
        """

        if is_stator:
            len_nocth = len(self.machine.stator.notch)
        else:
            len_nocth = len(self.machine.rotor.notch)

        # If there is any notch, then do nothing
        if len_nocth == 0:
            return

        if not is_stator:
            # A MC machine has the possibility to have a single notch set
            if len_nocth > 1:
                self.get_logger().info("A Motor-cad machine can only have one notch set")
                self.get_logger().info("Only the first notch set will be added")

            if isinstance(self.machine.rotor.notch[0].notch_shape, SlotM19):
                self.add_rule_notch(is_stator)
                self.get_logger().warning(
                    "Approximation: top of slot is flat in Pyleecan contrary to MC top is rounded"
                )

            else:
                self.get_logger().error("Only the slotM19 can be converted")

        else:
            self.get_logger().error("Motor-CAD machine can't have stator notch")
    from .....Classes.SlotW61 import SlotW61
    from .....Classes.SlotW62 import SlotW62
    from .....Classes.SlotW29 import SlotW29


    def convert_pole_to_other(self):
        """Selects correct pole and implements it in dict
        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        Returns
        ---------
        """
        # conversion to motor-cad
        pole_type = self.machine.rotor.slot

        # selection type of pole
        if isinstance(pole_type, SlotW61):
            name_pole = "Sync_Salient_Pole"

        elif isinstance(pole_type, SlotW62):
            name_pole = "Sync_Parallel_Tooth"

        elif isinstance(pole_type, SlotW29):
            name_pole = "Sync_Parallel_Slot"

        else:
            raise NotImplementedError(
                f"Type of pole {pole_type.__class__.__name__} has not equivalent or has not been implementated"
            )

        # writting in dict
        if "[Design_Options]" not in self.other_dict:
            self.other_dict["[Design_Options]"] = {"Sync_Rotor": name_pole}
        else:
            self.other_dict["[Design_Options]"]["Sync_Rotor"] = name_pole

        self.get_logger().info(
            f"Conversion {pole_type.__class__.__name__} into {name_pole}"
        )
