    from pyleecan.Classes.RuleSimple import RuleSimple


    def add_rule_rotor_slotW23(self, is_stator):
        """Create and adapt all the rules related to slotW23
        Extend rules_list within Converter object
        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        if is_stator:
            raise KeyError("Those rules are for rotor slot only")

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Bars"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_[T]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Width_[T]"],
                P_obj_path=f"machine.rotor.slot.W1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_Depth_[T]"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Tip_Angle_[T]"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="deg",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Depth_[T]"],
                P_obj_path=f"machine.rotor.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Width_[T]"],
                P_obj_path=f"machine.rotor.slot.W2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_rotor_slotW26(self, is_stator):
        """Create and adapt all the rules related to slotW23 (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        if is_stator:
            raise KeyError("Those rules are for rotor slot only")

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Bars"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_[T]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_Depth_[T]"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Width_[T]"],
                P_obj_path=f"machine.rotor.slot.R1",
                unit_type="m",
                scaling_to_P=0.5,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_rotor_slotW30(self, is_stator):
        """Create and adapt all the rules related to slotW23 (lam radius,...)
        Extend rules_list within Converter object
        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        if is_stator:
            raise KeyError("Those rules are for rotor slot only")

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Bars"],
                P_obj_path=f"machine.rotor.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_[T]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Opening_Depth_[T]"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Rotor_Tooth_Width_T"],
                P_obj_path=f"machine.rotor.slot.W3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Bar_Depth_[T]"],
                P_obj_path=f"machine.rotor.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "BarT_Opening_Radius"],
                P_obj_path=f"machine.rotor.slot.R1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "BarT_Opening_Radius"],
                P_obj_path=f"machine.rotor.slot.R2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_condtype11(self, is_stator):
        """Create and adapt all the rules related to condtype11
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            True slot is in stator, False slot is in rotor
        """
        # definie the correct position in rotor or in stator
        if is_stator == True:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        # conversion problem, possibility of having these rules
        """
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "NumberStrandsHand"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Nwppc_rad",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "NumberStrandsHand"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Nwppc_tan",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )"""

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Winding_Design]", "Copper_Height"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Wwire",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Winding_Design]", "Copper_Width"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Hwire",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        # not implemented
        """
        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Calc_Options]", "WireInsThicknessCalculation"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Wins_wire",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )"""

        self.rules_list.append(
            RuleComplex(fct_name="end_winding_lenght", folder="MotorCAD")
        )
