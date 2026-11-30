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
