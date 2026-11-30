    from .....Classes.LamSlotWind import LamSlotWind
    from .....Classes.SlotW63 import SlotW63
    from .....Classes.SlotW62 import SlotW62
    from .....Classes.SlotW29 import SlotW29


    def convert_pole_to_P(self):
        """Selects correct pole and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        """

        pole_type = self.other_dict["[Design_Options]"]["Sync_Rotor"]

        # initialisation to set the pole in rotor
        self.machine.rotor = LamSlotWind()
        self.machine.rotor.is_stator = False
        self.machine.rotor.is_internal = True

        # set the pole in obj machine, and add particularity to pole
        if pole_type == "Sync_Salient_Pole":
            self.machine.rotor.slot = SlotW62()

        elif pole_type == "Sync_Parallel_Tooth":
            self.machine.rotor.slot = SlotW63()

        elif pole_type == "Sync_Parallel_Slot":
            self.machine.rotor.slot = SlotW29()
            self.machine.rotor.slot.H1 = 0
            self.get_logger().info("Approximation for tip angle, not possible in pyleecan")

        else:
            raise NotImplementedError(
                f"Type of pole {pole_type} has not equivalent in pyleecan or has not been implementated"
            )

        self.get_logger().info(
            f"Conversion {pole_type} into {type(self.machine.rotor.slot).__name__}"
        )

        if isinstance(pole_type, SlotW63):
            self.get_logger().warning(
                f"SlotW62 : Approximation for W2 has not equivalent in Motor-CAD"
            )
    from .....Classes.Skew import Skew


    def convert_skew_to_P(self):
        """Selects correct skew and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # conversion to pyleecan
        if "SkewType" in self.other_dict["[Magnetics]"]:
            skew_type = self.other_dict["[Magnetics]"]["SkewType"]
        else:
            skew_type = 0

        if skew_type == 2:
            # initialisation to set the skew in rotor
            self.machine.rotor.skew = Skew()

            self.get_logger().info(f"Conversion skew ")
    from .....Classes.LamSquirrelCage import LamSquirrelCage
    from .....Classes.SlotW11_2 import SlotW11_2
    from .....Classes.SlotW30 import SlotW30
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW26 import SlotW26


    def convert_slot_rotor_to_P(self):
        """Selects correct slot for rotor and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        slot_type = self.other_dict["[Design_Options]"]["Top_Bar"]

        # initialisation to set the slot in rotor
        self.machine.rotor = LamSquirrelCage()
        self.machine.rotor.is_stator = False
        self.machine.rotor.is_internal = True

        # set the slot in obj machine, and add particularity
        if slot_type == "Parallel_Tooth":
            self.machine.rotor.slot = SlotW11_2()
            self.machine.rotor.slot.is_cstt_tooth = True
            self.machine.rotor.slot.H1_is_rad = True

        elif slot_type == "Round":
            self.machine.rotor.slot = SlotW26()
            self.machine.rotor.slot.H1 = 0
            self.machine.rotor.slot.R2 = 0

        elif slot_type == "Rectangular":
            self.machine.rotor.slot = SlotW23()
            self.machine.rotor.slot.H1_is_rad = True

        elif slot_type == "Pear":
            self.machine.rotor.slot = SlotW30()

        else:
            raise NotImplementedError(
                f"Type of slot {slot_type} has not equivalent or has not been implementated"
            )

        self.get_logger().info(
            f"Conversion {slot_type} into {type(self.machine.rotor.slot).__name__}"
        )

        # Motor-Cad has possibility to have 2 slots, nested one on top of the other
        # We have dicided to select just the top_BAR
        if self.other_dict["[Design_Options]"]["Bottom_Bar"] != None:
            self.get_logger().error(
                f"Conversion with 2 slot in rotor is not accept in Pyleecan"
            )
    from .....Classes.LamSlotWind import LamSlotWind
    from .....Classes.SlotW11 import SlotW11
    from .....Classes.SlotW14 import SlotW14
    from .....Classes.SlotW21 import SlotW21
    from .....Classes.SlotW23 import SlotW23
    from .....Classes.SlotW29 import SlotW29
    from .....Classes.Material import Material


    def convert_slot_to_P(self):
        """Selects correct slot and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        slot_type = self.other_dict["[Calc_Options]"]["Slot_Type"]

        # initialisation to set the slot in stator
        dict_machine = self.machine.stator.as_dict()
        self.machine.stator = LamSlotWind(init_dict=dict_machine)

        # set the slot in obj machine, and add particularity
        if slot_type == "Parallel_Tooth":
            if self.other_dict["[Dimensions]"]["Slot_Corner_Radius"] == 0:
                self.machine.stator.slot = SlotW23()
                self.machine.stator.slot.is_cstt_tooth = True
                self.machine.stator.slot.H1_is_rad = True
                self.machine.stator.is_internal = False

            else:
                self.machine.stator.slot = SlotW11()
                self.machine.stator.slot.is_cstt_tooth = True
                self.machine.stator.slot.H1_is_rad = True
                self.machine.stator.is_internal = False
                self.get_logger().warning(
                    "Approximation: top of slot is flat in Pyleecan contrary to MC top is rounded"
                )

        elif slot_type == "Parallel_Tooth_SqBase":
            self.machine.stator.slot = SlotW14()
            self.machine.stator.is_internal = False
            self.machine.stator.slot.H1_is_rad = True
            self.machine.stator.slot.wedge_type = 1

        elif slot_type == "Parallel_Slot":
            self.machine.stator.slot = SlotW21()
            self.machine.stator.slot.H1_is_rad = True
            self.machine.stator.is_internal = False

        elif slot_type == "Tapered_Slot":
            if self.other_dict["[Dimensions]"]["Slot_Corner_Radius"] == 0:
                self.machine.stator.slot = SlotW23()
                self.machine.stator.slot.is_cstt_tooth = False
                self.machine.stator.slot.H1_is_rad = True
                self.machine.stator.is_internal = False

            else:
                self.machine.stator.slot = SlotW11()
                self.machine.stator.slot.is_cstt_tooth = False
                self.machine.stator.slot.H1_is_rad = True
                self.machine.stator.is_internal = False
                self.get_logger().warning(
                    "Approximation: top of slot is flat in Pyleecan contrary to MC top is rounded"
                )

        elif slot_type == "Form_Wound":
            self.machine.stator.slot = SlotW29()
            self.machine.stator.is_internal = False
            self.machine.stator.slot.wedge_type = 1

        elif slot_type == "Slotless":
            self.get_logger().error("Slotless has not equivalent in Pyleecan")

        else:
            raise NotImplementedError(
                f"type of slot {slot_type} has not equivalent in pyleecan or has not been implementated"
            )

        self.get_logger().info(
            f"Conversion {slot_type} into {type(self.machine.stator.slot).__name__}"
        )

        # selection type of wedge
        if "Wedge_Model" in self.other_dict["[Winding_Design]"]:
            wedge = self.other_dict["[Winding_Design]"]["Wedge_Model"]

        else:
            wedge = "Air"

        # set the correct wedge
        if wedge == "Air":
            self.machine.stator.slot.wedge_mat = None
        elif wedge == "Wedge":
            self.machine.stator.slot.wedge_mat = Material()
        elif wedge == "Wound_Space":
            self.machine.stator.slot.wedge_mat = None
            self.get_logger().info(
                f"Conversion Wound_Space for {type(self.machine.stator.slot).name} has no equivalent in pyleecan. No wedge defined in the converted slot"
            )

        else:
            self.machine.stator.slot.wedge_mat = None
            self.get_logger().warning(
                f"Error for conversion of wedge (unknow wedge type: {wedge}). No wedge defined in the converted slot"
            )
