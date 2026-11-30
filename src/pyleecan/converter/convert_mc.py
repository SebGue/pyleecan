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
    from .....Classes.Skew import Skew


    def convert_skew_to_other(self):
        """Selects correct skew and implements it in dict
        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        Returns
        ---------
        """

        if isinstance(self.machine.rotor.skew, Skew):
            self.add_rule_skew()
    from .....Classes.SlotW11_2 import SlotW11_2
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW26 import SlotW26
    from .....Classes.SlotW30 import SlotW30


    def convert_slot_rotor_to_other(self):
        """Selects correct slot for rotor and implements it in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # conversion to pyleecan
        slot = self.machine.rotor.slot

        # selection type of Slot
        if isinstance(slot, SlotW11_2):
            name_slot = "Parallel_Tooth"

        elif isinstance(slot, SlotW23):
            name_slot = "Rectangular"

        elif isinstance(slot, SlotW26):
            name_slot = "Round"

        elif isinstance(slot, SlotW30):
            name_slot = "Pear"

        else:
            raise NotImplementedError(
                f"Type of slot {name_slot} has not equivalent or has not been implementated"
            )

        self.get_logger().info(f"Conversion {slot.__class__.__name__} into {name_slot}")

        # writting in dict
        if "[Design_Options]" not in self.other_dict:
            self.other_dict["[Design_Options]"] = {"Top_Bar": name_slot}
        else:
            self.other_dict["[Design_Options]"]["Top_Bar"] = name_slot
    from .....Classes.SlotW11 import SlotW11
    from .....Classes.SlotW14 import SlotW14
    from .....Classes.SlotW21 import SlotW21
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW29 import SlotW29


    def convert_slot_to_other(self):
        """Selects correct slot and implements it in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        # conversion to pyleecan
        slot = self.machine.stator.slot

        # selection type of Slot
        if isinstance(slot, SlotW11):
            name_slot = "Parallel_Tooth"

        elif isinstance(slot, SlotW14):
            name_slot = "Parallel_tooth_SqB"

        elif isinstance(slot, SlotW21):
            name_slot = "Parallel_Slot"

        elif isinstance(slot, SlotW23):
            name_slot = "Tapered_slot"

        elif isinstance(slot, SlotW29):
            name_slot = "Form_Wound"

        else:
            raise NotImplementedError(
                f"Type of slot {name_slot} has not equivalent or has not been implementated"
            )
        self.get_logger().info(f"Conversion {slot.__class__.__name__} into {name_slot}")

        # writting in dict
        if "[Calc_Options]" not in self.other_dict:
            self.other_dict["[Calc_Options]"] = {"Slot_Type": name_slot}
        else:
            self.other_dict["[Calc_Options]"]["Slot_Type"] = name_slot
    from numpy import pi


    def init_other_unit(self):
        """Selects units and creates a dict with all conversion

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        self.other_unit_dict = {}

        # set length
        # pyleecan unit=m, MC unit = mm
        self.other_unit_dict["m"] = 0.001

        self.other_unit_dict["rad"] = 1
        self.other_unit_dict["deg"] = 180 / pi

        # conversion electrical degree
        pole_pair_number = self.machine.get_pole_pair_number()
        self.other_unit_dict["ED"] = (4 / pole_pair_number) * (pi / 180)

        self.other_unit_dict[None] = 1  # No unit => No scale
        self.other_unit_dict[""] = 1  # No unit => No scale
        self.other_unit_dict["-"] = 1  # No unit => No scale
        self.other_unit_dict["[]"] = 1  # No unit => No scale
    from .....Classes.CondType12 import CondType12
    from .....Classes.CondType11 import CondType11


    def convert_conductor_to_P(self, is_stator):
        """selects step to add rules for conductor in stator

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        if is_stator:
            winding = self.machine.stator.winding
        else:
            winding = self.machine.rotor.winding

        conductor_type = self.other_dict["[Winding_Design]"]["Wire_Type"]

        if conductor_type in ["AWG_Table", "Metric_Table", "Diameter_Input", "SWG_Table"]:
            winding.conductor = CondType12()

        elif conductor_type == "Rectangular":
            winding.conductor = CondType11()
            winding.conductor.Nwppc_rad = 1
            winding.conductor.Nwppc_tan = 2
        else:
            raise NotImplementedError(
                f"Type of conductor {conductor_type} has not equivalent or has not implement"
            )

        self.get_logger().info(
            f"Conversion {conductor_type} into {winding.conductor.__class__.__name__}"
        )
    from .....Classes.VentilationCirc import VentilationCirc
    from .....Classes.VentilationPolar import VentilationPolar
    from .....Classes.VentilationTrap import VentilationTrap


    def convert_duct_to_P(self, is_stator):
        """selection step to add rules for duct

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True lam is in stator, False lam is in rotor

        """
        # selection of lamination
        if is_stator:
            lam_name = "Stator"
            axial_vent = self.machine.stator.axial_vent

            # selection type layers
            if f"{lam_name}_Duct_Type" in self.other_dict["[Through_Vent]"]:
                type_duct = self.other_dict["[Through_Vent]"][f"{lam_name}_Duct_Type"]
            else:
                type_duct = f"No_{lam_name}_Ducts"

            # Selection type of duct
            if type_duct == f"No_{lam_name}_Ducts":
                return

            else:
                # CircularDuct
                if type_duct == "Circ_Ducts":
                    Ventilation_class = VentilationCirc

                # RectangularDuct
                elif type_duct == "Rect_Ducts":
                    # Error convert is not Implemented
                    self.get_logger().info("Rect_Ducts, Not Implemented")
                    # Ventilation_class = VentilationTrap
                    return

                else:
                    raise NotImplementedError(
                        f"Type of duct {type_duct} has any equivalent in pyleecan or has not been implemented"
                    )

            number_duct = self.other_dict["[Through_Vent]"]["CircularDuctLayers"]

        else:
            lam_name = "Rotor"
            axial_vent = self.machine.rotor.axial_vent

            # selection type layers
            if f"{lam_name}_Duct_Type" in self.other_dict["[Through_Vent]"]:
                type_duct = self.other_dict["[Through_Vent]"][f"{lam_name}_Duct_Type"]
            else:
                type_duct = f"No_{lam_name}_Ducts"

            # Selection type of duct
            if type_duct == f"No_{lam_name}_Ducts":
                self.get_logger().debug(f"No duct to convert at {lam_name}")
                return

            else:
                # CircularDuct
                if type_duct == f"{lam_name}_Circ_Ducts" or type_duct == "Circ_Ducts":
                    Ventilation_class = VentilationCirc

                # Shaft_spoke
                elif type_duct == f"{lam_name}_Shaft_Spoke_Ducts":
                    self.get_logger().info(f"ShaftSpoke ins't define in pyleecan")

                # Arcduct
                elif type_duct == f"{lam_name}_Arc_Ducts":
                    Ventilation_class = VentilationPolar

                # RectangularDuct
                elif type_duct == f"{lam_name}_Rect_Ducts" or type_duct == "Rect_Ducts":
                    # Error convert is not Implemented
                    self.get_logger().info("Rect_Ducts, Not Implemented")
                    return
                    # Ventilation_class = VentilationTrap

                else:
                    raise NotImplementedError(
                        f"Type of duct {type_duct} has any equivalent in pyleecan or has not been implemented"
                    )

                number_duct = self.other_dict["[Through_Vent]"][
                    f"{lam_name}CircularDuctLayers"
                ]

        # Duplication of the sets
        for duct_id in range(number_duct):
            axial_vent.append(Ventilation_class())

        self.get_logger().info(
            f"Conversion {type_duct} into {number_duct} {Ventilation_class.__name__}"
        )
    from .....Classes.LamHole import LamHole
    from .....Classes.HoleM52 import HoleM52
    from .....Classes.HoleM57 import HoleM57
    from .....Classes.HoleM60 import HoleM60
    from .....Classes.HoleM61 import HoleM61
    from .....Classes.HoleM62 import HoleM62
    from .....Classes.HoleM63 import HoleM63


    def convert_hole_to_P(self):
        """Selects correct hole and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        Returns
        ---------
        len_hole : int
            The number of hole
        """

        hole_type = self.other_dict["[Design_Options]"]["BPM_Rotor"]

        # Motor-CAD cannot have 2 different types of holes
        # initialisation to set the hole in rotor
        self.machine.rotor = LamHole()
        self.machine.rotor.is_stator = False
        self.machine.rotor.is_internal = True

        # set the hole in obj machine, and add particularity to hole
        if hole_type == "Embedded_Parallel":
            self.machine.rotor.hole.append(HoleM62())
            self.machine.rotor.hole[0].W0_is_rad = False

        elif hole_type == "Embedded_Radial":
            self.machine.rotor.hole.append(HoleM62())
            self.machine.rotor.hole[0].W0_is_rad = True

        elif hole_type == "Embedded_Breadloaf":
            self.machine.rotor.hole.append(HoleM63())
            self.machine.rotor.hole[0].top_flat = False

        elif hole_type == "Interior_Flat_Simple":
            self.machine.rotor.hole.append(HoleM63())
            self.machine.rotor.hole[0].top_flat = True
            self.get_logger().warning(
                f"HoleM63 : Approximation for H1, Pole Arc isn't present in Pyleecan"
            )

        elif hole_type == "Interior_Flat_Web":
            self.machine.rotor.hole.append(HoleM52())
            self.machine.rotor.hole[0].H2 = 0

        # possibility to have many set for the same Hole
        elif hole_type == "Interior_VSimple":
            number_hole = self.other_dict["[Dimensions]"]["VMagnet_Layers"]
            for hole_id in range(number_hole):
                self.machine.rotor.hole.append(HoleM60())

        elif hole_type == "Interior_VShape":
            number_hole = self.other_dict["[Dimensions]"]["VMagnet_Layers"]
            for hole_id in range(number_hole):
                self.machine.rotor.hole.append(HoleM57())
                self.get_logger().warning(
                    "HoleM57 : Approximation check the settings for HoleM57"
                )

        elif hole_type == "Interior_UShape":
            number_hole = self.other_dict["[Dimensions]"]["Magnet_Layers"]
            for hole_id in range(number_hole):
                self.machine.rotor.hole.append(HoleM61())

        else:
            raise NotImplementedError(
                f"Type of hole {hole_type} has not equivalent in pyleecan or has not been implementated"
            )

        # writing exception/approximation for Hole
        if isinstance(self.machine.rotor.hole[0], HoleM60):
            self.get_logger().warning(f"HoleM60 : Approximation for W3, Magnet_Post")

        if isinstance(self.machine.rotor.hole[0], HoleM63):
            self.get_logger().warning(f"HoleM63 : Approximation for W0")

        if isinstance(self.machine.rotor.hole[0], HoleM57):
            self.get_logger().warning(
                f"HoleM57 : Approximation Pole Arc has not equivalent in pyleecan "
            )

        self.get_logger().info(
            f"Conversion {hole_type} into {type(self.machine.rotor.hole[0]).__name__}"
        )
    from .....Classes.MachineSIPMSM import MachineSIPMSM
    from .....Classes.MachineIPMSM import MachineIPMSM
    from .....Classes.MachineSCIM import MachineSCIM
    from .....Classes.MachineWRSM import MachineWRSM


    def convert_machine_to_P(self):
        """Update machine with the correct machine type

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # conversion to Pyleecan
        motor_type = self.other_dict["[Calc_Options]"]["Motor_Type"]
        magnet_type = self.other_dict["[Design_Options]"]["BPM_Rotor"]

        # select machine type abd create it
        if motor_type == "BPM":
            if magnet_type in [
                "Surface_Radial",
                "Surface_Parallel",
                "Surface_Breadloaf",
                "Inset_Radial",
                "Inset_Parallel",
                "Inset_Breadloaf",
            ]:
                self.machine = MachineSIPMSM()
            else:
                # "Embedded_Parallel"
                # "Embedded_Radial"
                # "Embedded_Breadleaof"
                # "Interior_Flat(simple)"
                # "Interior_Flat(web)"
                # "Interior_V(simple)"
                # "Interior_V(web)"
                # "Interior_U-Shape"

                self.machine = MachineIPMSM()

        elif motor_type == "IM":
            self.machine = MachineSCIM()

        elif motor_type == "SYNC":
            self.machine = MachineWRSM()

        else:
            # exception if machine as not an equivalent in pyleecan
            raise NotImplementedError(
                f"Machine {motor_type} has not equivalent in pyleecan or has not been implementated"
            )

        self.get_logger().info(
            f"Conversion {motor_type} into {type(self.machine).__name__}"
        )
