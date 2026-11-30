    from .....Classes.RuleSimple import RuleSimple
    from .....Classes.RuleEquation import RuleEquation
    from .....Classes.RuleComplex import RuleComplex


    def add_rule_material_magnetics(self, path_P, material):
        """Create and adapt all the rules related to machine dimensions (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        if "MagneturValue" in self.other_dict[f"[{material}]"]:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=[f"[{material}]", "MagneturValue"],
                    P_obj_path=f"{path_P}.mag.mur_lin",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        if "MagnetBrValue" in self.other_dict[f"[{material}]"]:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=[f"[{material}]", "MagnetBrValue"],
                    P_obj_path=f"{path_P}.mag.Brm20",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        if "MagnetTempCoefBr" in self.other_dict[f"[{material}]"]:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=[f"[{material}]", "MagnetTempCoefBr"],
                    P_obj_path=f"{path_P}.mag.alpha_Br",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        if "LaminationThickness" in self.other_dict[f"[{material}]"]:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=[f"[{material}]", "LaminationThickness"],
                    P_obj_path=f"{path_P}.mag.Wlam",
                    unit_type="",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        self.rules_list.append(
            RuleComplex(
                fct_name="curve_B(H)",
                folder="MotorCAD",
                param_dict={"material": material, "path_P": path_P},
            )
        )
    from .....Classes.RuleComplex import RuleComplex


    def add_rule_skew(self):
        """Create and adapt all the rules related to skew
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """

        self.rules_list.append(
            RuleComplex(
                fct_name="skew",
                folder="MotorCAD",
            )
        )
    from ......Classes.RuleSimple import RuleSimple


    def add_rule_holeM52(self, hole_id):
        """Create and adapt all the rules related to Hole
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        hole_id : int
            A int to know the number of hole
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].Zh",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Bridge_Thickness"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Width"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Web_Thickness"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_holeM57(self, hole_id):
        """Create and adapt all the rules related to Hole
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        hole_id : int
            A int to know the number of hole
        """

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"Pole_Number"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].Zh",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"BridgeThickness_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"MagnetThickness_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"PoleVAngle_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W0",
                unit_type="deg",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"VShapeMagnetPost_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"WebThickness_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", f"MagnetBarWidth_Array[{hole_id}]"],
                P_obj_path=f"machine.rotor.hole[{hole_id}].W4",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(
                fct_name="interior_V_web_holeM57",
                folder="MotorCAD",
                param_dict={"hole_id": hole_id},
            )
        )
