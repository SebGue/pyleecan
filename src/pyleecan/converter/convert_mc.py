    from .....Classes.LamSlotMag import LamSlotMag
    from .....Classes.SlotM11 import SlotM11
    from .....Classes.SlotM12 import SlotM12
    from .....Classes.SlotM13 import SlotM13
    from .....Classes.SlotM14 import SlotM14
    from .....Classes.SlotM15 import SlotM15
    from .....Classes.SlotM16 import SlotM16


    def convert_magnet_to_P(self):
        """Selects correct magnet and implements it in obj machine

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        # conversion to pyleecan
        magnet_type = self.other_dict["[Design_Options]"]["BPM_Rotor"]

        # initialisation to set the slot in stator
        self.machine.rotor = LamSlotMag()

        # set the slot in obj machine, and add particularity
        if magnet_type == "Surface_Radial":
            self.machine.rotor.slot = SlotM14()
            self.machine.rotor.slot.H0 = 0  # slot is on surface

        elif magnet_type == "Surface_Parallel":
            self.machine.rotor.slot = SlotM15()
            self.machine.rotor.slot.H0 = 0  # slot is on surface

        elif magnet_type == "Surface_Breadloaf":
            self.machine.rotor.slot = SlotM13()
            self.machine.rotor.slot.H0 = 0  # slot is on surface

        elif magnet_type == "Inset_Radial":
            self.machine.rotor.slot = SlotM11()

        elif magnet_type == "Inset_Parallel":
            self.machine.rotor.slot = SlotM15()
            self.machine.rotor.slot.H0 = 0.001  # To pass the check for inset parallel
            self.get_logger().warning(
                "Approximation for slotM15 hasn't equivalent in Pyleecan"
            )

        elif magnet_type == "Inset_Breadloaf":
            self.machine.rotor.slot = SlotM12()

        elif magnet_type == "Spoke":
            self.machine.rotor.slot = SlotM16()

        else:
            raise NotImplementedError(
                f"type of magnet {magnet_type} has not equivalent in pyleecan or has not been implementated"
            )

        self.machine.rotor.is_stator = False
        self.machine.rotor.is_internal = True
        other_value = self.other_dict["[Dimensions]"]["Pole_Number"]
        self.machine.rotor.set_pole_pair_number(other_value // 2)

        self.get_logger().info(
            f"Conversion {magnet_type} into {type(self.machine.rotor.slot).__name__}"
        )
    def convert_material_to_P(self, path_P):
        """Selects correct material path and return path in file.mot

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        Returns
        ---------
        material_path : string
            Path to select material in file .mot
        """

        # creation material dict
        dict_material = {
            "machine.shaft.mat_type": ("Material_Shaft_[A]"),
            "machine.frame.mat_type": (""),  # Material_Housing_Active
            "machine.rotor.slot.wedge_mat": ("Material_RotorWedge"),
            "machine.rotor.winding.conductor.cond_mat": ("Material_Copper_-_Active"),
            "machine.rotor.winding.conductor.ins_mat": (""),
            "machine.rotor.mat_type": ("Material_Rotor_Lam_Tooth"),
            "machine.rotor.ring_mat": ("Material_Rotor_Cage_Top"),
            "machine.stator.slot.wedge_mat": ("Material_SlotWedge"),
            "machine.rotor.magnet.mat_type": ("Material_Magnet"),
            "machine.stator.mat_type": ("Material_Stator_Lam_Tooth"),
            "machine.stator.winding.conductor.cond_mat": ("Material_Copper_-_Active"),
            "machine.stator.winding.conductor.ins_mat": (""),
        }

        if "[" in path_P:
            path_P_split = path_P.split("[")
            # check if material is a hole
            if path_P_split[0] == "machine.rotor.hole":
                material_path = "Material_Magnet"
            else:
                IndexError("Problem in material path")

        # select the correct position of material into dict
        else:
            material_path = dict_material[path_P]

        if material_path != "":
            try:
                material_path = self.other_dict["[Material]"][material_path]
            except:
                material_path = ""

        return material_path
    from .....Classes.NotchEvenDist import NotchEvenDist
    from .....Classes.SlotM19 import SlotM19


    def convert_notch_to_P(self, is_stator):
        """selects step to add rules for notch

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : bool
            True slot is in stator, False slot is in rotor
        """
        if not is_stator:
            # In .mot file :
            #   If the machine have notch => PoleNotchDepth > 1
            #   If the machine have any notch => PoleNotchDepth do not exist
            #                                    OR PoleNotchDepth = 0
            if "PoleNotchDepth" in self.other_dict["[Dimensions]"]:
                Notch_depth = self.other_dict["[Dimensions]"]["PoleNotchDepth"]
            else:
                Notch_depth = 0

            if Notch_depth != 0:
                # MC has one set of notch and just equivalent of slotM19
                self.machine.rotor.notch.append(NotchEvenDist())
                self.machine.rotor.notch[0].notch_shape = SlotM19()

                self.get_logger().info("Add notch for rotor")
                self.get_logger().warning(
                    "Approximation: top of slot is flat in Pyleecan contrary to MC top is rounded"
                )
        else:
            self.get_logger().error("MC machine can't have notch in stator")
    from os.path import join, isfile
    from numpy import pi


    def convert_other_to_dict(self, file_path):
        """converts file .mot into dict and creates other_unit_dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        file_path : str
            Path to the file to convert

        Returns
        ----------
        other_dict: dict
            dict with param present in file .mot without unit
        other_unit_dict : dict
            dict with unit to make conversion (key: unit family, value: factor)
        """

        list_path = file_path.split(".")
        if not list_path[-1] == "mot":
            raise ValueError("The file is not a .mot, please select a .mot to convert")
        if not isfile(file_path):
            raise ValueError(f"Error: This file doesn't exist: {file_path}")
        else:
            with open(join(file_path, file_path)) as file:
                ####
                # .mot files are organized as follow:
                # the file is compose different part, with a title into [], and after a list of value, after restart an other part, we have a space
                # Example :
                # [Dimensions]
                # Stator_Lam_Dia=130
                # Stator_Bore=80
                # Airgap=1

                # [Design_Options]
                # BPM_Rotor=Surface_Radial
                # Top_Bar=Round
                # Bottom_Bar=Rectangular
                ####

                ####
                # other_dict = {
                #   [Dimensions] = {
                #        Stator_Lam_Dia : 130
                #        Stator_Bore : 80
                #        Airgap : 1
                #       }
                #
                #   [Design_Options] = {
                #       BPM_Rotor : Surface_Radial
                #       Top_Bar : Round
                #       Bottom_Bar : Rectangular
                #       }
                # }
                ####

                other_dict = {}
                for line in file:
                    # deleted \n in line
                    line = line.strip("\n")
                    # separation different part like .mot
                    if line == "":
                        pass
                    elif line[0] == "[":
                        temp_dict = {}
                        other_dict[line] = temp_dict

                    else:
                        # lb = line before =
                        lb = line.split("=")
                        value = lb[1]

                        # changement type after equal (value)
                        if isint(value):
                            value = int(value)
                        elif value == "True":
                            value = True
                        elif value == ("False"):
                            value = False
                        elif isfloat(value):
                            value = float(value)

                        if value == (""):
                            pass
                        else:
                            temp_dict[lb[0]] = value

                # Extract unit dict
                other_unit_dict_temp = other_dict["[Units]"]
                other_unit_dict = {}

                # set length
                unit = other_unit_dict_temp["Units_Length"]
                if unit == "mm":
                    other_unit_dict["m"] = 0.001
                    # we want to have m so we need to multiply by 0.001
                elif unit == "m":
                    other_unit_dict["m"] = 1

                other_unit_dict["rad"] = 1
                other_unit_dict["deg"] = pi / 180

                pole_number = other_dict["[Dimensions]"]["Pole_Number"]

                other_unit_dict["ED"] = (2 / pole_number) * (pi / 180)
                # we want to have rad so we need to multiply by 2/pole_number
                other_unit_dict[None] = 1  # No unit => No scale
                other_unit_dict[""] = 1  # No unit => No scale
                other_unit_dict["-"] = 1  # No unit => No scale
                other_unit_dict["[]"] = 1  # No unit => No scale

                self.other_dict = other_dict
                self.other_unit_dict = other_unit_dict


    # conversion value in float
    def isfloat(value):
        try:
            float(value)
            return True
        except ValueError:
            return False


    # conversion value in int
    def isint(value):
        try:
            int(value)
            return True
        except ValueError:
            return False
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
