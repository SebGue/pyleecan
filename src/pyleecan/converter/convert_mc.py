    from .....Classes.CondType12 import CondType12
    from .....Classes.CondType13 import CondType13


    def convert_conductor_to_other(self, is_stator):
        """selects step to add rules for conductor

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # selection if conductor is in stator or rotor
        if is_stator:
            conductor_type = self.machine.stator.winding.conductor
        else:
            conductor_type = self.machine.rotor.winding.conductor

        if isinstance(conductor_type, CondType12):
            conductor_name = "AWG_Table"

        elif isinstance(conductor_type, CondType13):
            conductor_name = "Rectangular"
        else:
            raise NotImplementedError(
                f"Type of conductor {conductor_type.__class__.__name__} has not equivalent or has not implement"
            )

        # writting in dict
        if "[Winding_Design]" not in self.other_dict:
            self.other_dict["[Winding_Design]"] = {"Wire_Type": conductor_name}
        else:
            self.other_dict["[Winding_Design]"]["Wire_Type"] = conductor_name

        self.get_logger().info(
            f"Conversion {conductor_type.__class__.__name__} into {conductor_name}"
        )
    from .....Classes.VentilationCirc import VentilationCirc
    from .....Classes.VentilationPolar import VentilationPolar
    from .....Classes.VentilationTrap import VentilationTrap


    def convert_duct_to_other(self, is_stator):
        """selects step to add rules for duct

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor
        """
        # Single type
        # Multi set

        if is_stator:
            lam_name_MC = "Stator"
            axial_vent = self.machine.stator.axial_vent

        else:
            lam_name_MC = "Rotor"
            axial_vent = self.machine.rotor.axial_vent

        # If there is any axial_vent, then do nothing
        if len(axial_vent) == 0:
            return

        elif len(axial_vent) > 1:
            for duct in axial_vent:
                if isinstance(duct, axial_vent[0].__class__):
                    self.get_logger().error(
                        "A Motor-cad machine can only have one type of axial duct"
                    )
                    break

        # selection type duct, single type in Motor-CAD
        if isinstance(axial_vent[0], VentilationCirc):
            # CircularDuct
            duct_MC_name = "Rotor_Circular_Ducts"

        elif isinstance(axial_vent[0], VentilationPolar):
            # Arcduct
            duct_MC_name = "Rotor_Arc_Ducts"

        elif isinstance(axial_vent[0], VentilationTrap):
            # RectangularDuct
            duct_MC_name = "Rotor_Rectangular_Ducts"
        else:
            raise NotImplementedError(
                f"Type of duct {axial_vent[0].__name__} has not equivalent or has not been implementated"
            )

        # writting in dict
        if "[Through_Vent]" not in self.other_dict:
            self.other_dict["[Through_Vent]"] = {f"{lam_name_MC}_Duct_Type": duct_MC_name}
        else:
            self.other_dict["[Through_Vent]"][f"{lam_name_MC}_Duct_Type"] = duct_MC_name

        self.get_logger().info(f"Conversion {axial_vent[0].__name__} into {duct_MC_name}")
    from .....Classes.HoleM52 import HoleM52
    from .....Classes.HoleM57 import HoleM57
    from .....Classes.HoleM60 import HoleM60
    from .....Classes.HoleM61 import HoleM61
    from .....Classes.HoleM62 import HoleM62
    from .....Classes.HoleM63 import HoleM63


    def convert_hole_to_other(self):
        """Selects correct hole and implements it in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        Returns
        ---------
        len_hole : int
            The number of hole
        """

        # conversion to motor-cad
        hole = self.machine.rotor.hole[0]
        hole_type = type(hole).__name__

        # Check that every set of hole have the same type
        for current_hole in self.machine.rotor.hole:
            if isinstance(current_hole, hole.__class__):
                self.get_logger().error(
                    "In motor-cad, we have just the possibility to set the same type of hole, so we select the first hole"
                )

        # selection type of Slot
        if isinstance(hole, HoleM52):
            name_hole = "Interior_Flat(web)"

        elif isinstance(hole, HoleM57):
            name_hole = "Interior_V(web)"

        elif isinstance(hole, HoleM60):
            name_hole = "Interior_V(simple)"
            self.get_logger().warning(f"Approximation for W3, Magnet_Post")

        elif isinstance(hole, HoleM61):
            name_hole = "Interior_U-Shape"

        elif isinstance(hole, HoleM62):
            if self.machine.rotor.hole.W0_is_rad == False:
                name_hole = "Embedded_Parallel"
            else:
                name_hole = "Embedded_Radial"

        elif isinstance(hole, HoleM63):
            if hole.top_flat == False:
                name_hole = "Embedded_Breadleaof"
            else:
                name_hole = "Interior_Flat(simple)"

        else:
            raise NotImplementedError(
                f"Type of hole {hole_type} has not equivalent or has not been implementated"
            )

        # writting in dict
        if "[Design_Options]" not in self.other_dict:
            self.other_dict["[Design_Options]"] = {"BPM_Rotor": name_hole}
        else:
            self.other_dict["[Design_Options]"]["BPM_Rotor"] = name_hole

        self.get_logger().info(f"Conversion {hole_type} into {name_hole}")
    from .....Classes.MachineSIPMSM import MachineSIPMSM
    from .....Classes.MachineIPMSM import MachineIPMSM
    from .....Classes.MachineSCIM import MachineSCIM
    from .....Classes.MachineWRSM import MachineWRSM


    def convert_machine_to_other(self):  # conversion to MotorCAD
        """Update other_dict with the correct machine type

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # check the direction of conversion
        motor_type = type(self.machine).__name__

        # selection type of machine

        if isinstance(self.machine, MachineSIPMSM):
            name_machine = "BPM"

        elif isinstance(self.machine, MachineIPMSM):
            name_machine = "BPM"

        elif isinstance(self.machine, MachineSCIM):
            name_machine = "IM"

        elif isinstance(self.machine, MachineWRSM):
            name_machine = "SYNC"

        else:
            raise NotImplementedError(
                f"Machine {motor_type} has not equivalent or has not been implementated"
            )

        self.get_logger().info(f"Conversion {motor_type} into {name_machine}")

        # writting in dict
        if "[Calc_Options]" not in self.other_dict:
            self.other_dict["[Calc_Options]"] = {"Motor_Type": name_machine}
        else:
            self.other_dict["[Calc_Options]"]["Motor_Type"] = name_machine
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
