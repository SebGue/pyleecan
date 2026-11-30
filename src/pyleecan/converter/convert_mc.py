    from ......Classes.RuleSimple import RuleSimple


    def add_rule_ventilationTrap(self, is_stator, duct_id):
        """Create and adapt all the rules related to duct
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        duct_id : int
            a int to know the number of duct
        """

        if is_stator:
            lam_name_MC = "Stator"

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"iCircularDuctL{duct_id}RadialDiameter",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].H0",
                    unit_type="m",
                    scaling_to_P=0.5,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_OffsetAngle[{duct_id}]",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].Alpha0",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_ChannelDiameter[{duct_id}]",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].D0",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"CircularDuctL{duct_id}Channels",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].Zh",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_Width[{duct_id}]",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].W1",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_Width[{duct_id}]",
                    ],
                    P_obj_path=f"machine.stator.axial_vent[{duct_id}].W2",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        else:
            lam_name_MC = "Rotor"
            lam_name_py = "rotor"

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctlayers_RadialDiameter[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].H0",
                    unit_type="m",
                    scaling_to_P=0.5,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_OffsetAngle[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].Alpha0",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_ChannelDiameter[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].D0",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_Channels[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].Zh",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_Width[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].W1",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=[
                        "[Through_Vent]",
                        f"{lam_name_MC}RectangularDuctLayer_Width[{duct_id}]",
                    ],
                    P_obj_path=f"machine.{lam_name_py}.axial_vent[{duct_id}].W2",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )
    from ......Classes.RuleSimple import RuleSimple


    def add_rule_parallel_slot_slotW29(self):
        """Create and adapt all the rules related to Pole
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Poles"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"PoleTipRadialDepth"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"SyncRotorSlot_Depth"],
                P_obj_path=f"machine.rotor.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"SyncRotorSlot_Width"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"SyncRotorSlot_Width"],
                P_obj_path=f"machine.rotor.slot.W1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"SyncRotorSlot_Width"],
                P_obj_path=f"machine.rotor.slot.W2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation


    def add_rule_parallel_tooth_slotW63(self):
        """Create and adapt all the rules related to Pole
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Poles"],
                P_obj_path="machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Pole_Depth"],
                P_obj_path="machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Pole_Angle"],
                P_obj_path="machine.rotor.slot.H1",
                unit_type="deg",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        # W2 has no equivalent in MC
        # self.rules_list.append(
        #     RuleSimple(
        #         other_key_list=["[Dimensions]", f""],
        #         P_obj_path=f"machine.rotor.slot.W2",
        #         unit_type="m",
        #         scaling_to_P=1,
        #         file_name=__file__,
        #     )
        # )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "PoleTipRadialDepth"],
                P_obj_path="machine.rotor.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Pole_Width"],
                P_obj_path="machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleEquation(
                param=[
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Pole_Tip_Width"],
                        "variable": "y",
                    },
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Pole_Width"],
                        "variable": "a",
                    },
                    {
                        "src": "pyleecan",
                        "path": "machine.rotor.slot.W1",
                        "variable": "x",
                    },
                ],
                unit_type="m",
                equation="2*y + a = x",
                file_name=__file__,
            )
        )
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_salient_pole_slotW62(self):
        """Create and adapt all the rules related to Pole
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Poles"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Depth"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Rotor_Coil_Width"],
                P_obj_path=f"machine.rotor.slot.W2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Rotor_Coil_Depth"],
                P_obj_path=f"machine.rotor.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Width"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Liner_Pole_Tip"],
                P_obj_path=f"machine.rotor.slot.H3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Liner_Pole_Side"],
                P_obj_path=f"machine.rotor.slot.W3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleEquation(
                param=[
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Slot_Depth"],
                        "variable": "y",
                    },
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Pole_Tip_Width"],
                        "variable": "a",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.rotor.slot.W1",
                        "variable": "x",
                    },
                ],
                unit_type="m",
                equation="2*y + a = x",
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(fct_name="salient_pole_slotW62", folder="MotorCAD")
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotM11(self):
        """Create and adapt all the rules related to slotM11
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Arc_[ED]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="ED",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Arc_[ED]"],
                P_obj_path=f"machine.rotor.slot.W1",
                unit_type="ED",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotM12(self):
        """Create and adapt all the rules related to slotM12
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(fct_name="inset_breadloaf_slotM12", folder="MotorCAD")
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotM13(self):
        """Create and adapt all the rules related to slotM13
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(fct_name="surface_breadloaf_slotM13", folder="MotorCAD")
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotM14(self):
        """Create and adapt all the rules related to slotM14
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Arc_[ED]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="ED",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Arc_[ED]"],
                P_obj_path=f"machine.rotor.slot.W1",
                unit_type="ED",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(fct_name="surface_radial_slotM14", folder="MotorCAD")
        )
