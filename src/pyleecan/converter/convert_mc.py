    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_slotM15(self):
        """Create and adapt all the rules related to slotM15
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
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Arc_[ED]"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="ED",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        if self.machine.rotor.slot.H0 != 0:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Magnet_Thickness"],
                    P_obj_path=f"machine.rotor.slot.H0",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )
            self.rules_list.append(
                RuleComplex(fct_name="inset_parallel_slotM15", folder="MotorCAD")
            )

        else:
            self.rules_list.append(
                RuleComplex(fct_name="surface_parallel_slotM15", folder="MotorCAD")
            )
    from pyleecan.Classes.RuleSimple import RuleSimple


    def add_rule_slotM16(self):
        """Create and adapt all the rules related to slotM16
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
                other_key_list=["[Dimensions]", "Magnet_Opening"],
                P_obj_path=f"machine.rotor.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Thickness"],
                P_obj_path=f"machine.rotor.slot.W1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Inset"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Magnet_Inset"],
                P_obj_path=f"machine.rotor.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotW11(self, is_stator):
        """Create and adapt all the rules related to slotW11 (lam radius,...)
        Extend self.rules_list within Converter object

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

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Number"],
                P_obj_path=f"machine.{lam_name}.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Opening"],
                P_obj_path=f"machine.{lam_name}.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        if self.machine.stator.slot.is_cstt_tooth:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Tooth_Width"],
                    P_obj_path=f"machine.{lam_name}.slot.W3",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        else:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Slot_Width_Top"],
                    P_obj_path=f"machine.{lam_name}.slot.W1",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Slot_Width_Bottom"],
                    P_obj_path=f"machine.{lam_name}.slot.W2",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Corner_Radius"],
                P_obj_path=f"machine.{lam_name}.slot.R1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        if not self.is_P_to_other:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Tooth_Tip_Angle"],
                    P_obj_path=f"machine.{lam_name}.slot.H1",
                    unit_type="deg",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(RuleComplex(fct_name="slotW11_H1", folder="MotorCAD"))

            self.rules_list.append(
                RuleEquation(
                    param=[
                        {
                            "src": "other",
                            "path": ["[Dimensions]", "Slot_Depth"],
                            "variable": "y",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H2",
                            "variable": "x",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H1",
                            "variable": "a",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H0",
                            "variable": "b",
                        },
                    ],
                    unit_type="m",
                    equation="y = b+a+x",
                    file_name=__file__,
                )
            )

        else:
            raise ValueError(
                "Conversion of tooth_tip_depth_H1 impossible because it is not in rad"
            )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotW14(self, is_stator):
        """Create and adapt all the rules related to slotW14 (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        if is_stator == True:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Number"],
                P_obj_path=f"machine.{lam_name}.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Opening"],
                P_obj_path=f"machine.{lam_name}.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Width"],
                P_obj_path=f"machine.{lam_name}.slot.W3",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Angle"],
                P_obj_path=f"machine.{lam_name}.slot.H1",
                unit_type="deg",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(RuleComplex(fct_name="slotW14_H1", folder="MotorCAD"))

        self.rules_list.append(
            RuleEquation(
                param=[
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Slot_Depth"],
                        "variable": "y",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.{lam_name}.slot.H3",
                        "variable": "x",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.{lam_name}.slot.H1",
                        "variable": "a",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.{lam_name}.slot.H0",
                        "variable": "b",
                    },
                ],
                unit_type="m",
                equation="y = x+a+b",
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotW21(self, is_stator):
        """Create and adapt all the rules related to slotW21 (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """
        if is_stator == True:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Number"],
                P_obj_path=f"machine.{lam_name}.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Opening"],
                P_obj_path=f"machine.{lam_name}.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Width"],
                P_obj_path=f"machine.{lam_name}.slot.W1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Width"],
                P_obj_path=f"machine.{lam_name}.slot.W2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        if not self.is_P_to_other:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Tooth_Tip_Angle"],
                    P_obj_path=f"machine.{lam_name}.slot.H1",
                    unit_type="deg",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(RuleComplex(fct_name="slotW21_H1", folder="MotorCAD"))

            self.rules_list.append(
                RuleEquation(
                    param=[
                        {
                            "src": "other",
                            "path": ["[Dimensions]", "Slot_Depth"],
                            "variable": "y",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H2",
                            "variable": "x",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H1",
                            "variable": "a",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.{lam_name}.slot.H0",
                            "variable": "b",
                        },
                    ],
                    unit_type="m",
                    equation="y = b+a+x",
                    file_name=__file__,
                )
            )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_slotW23(self, is_stator):
        """Create and adapt all the rules related to slotW23 (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """

        if is_stator == True:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Number"],
                P_obj_path=f"machine.{lam_name}.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Opening"],
                P_obj_path=f"machine.{lam_name}.slot.W0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        if self.machine.stator.slot.is_cstt_tooth:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Tooth_Width"],
                    P_obj_path=f"machine.{lam_name}.slot.W3",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )
        else:
            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Slot_Width_Top"],
                    P_obj_path=f"machine.{lam_name}.slot.W1",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

            self.rules_list.append(
                RuleSimple(
                    other_key_list=["[Dimensions]", "Slot_Width_Bottom"],
                    P_obj_path=f"machine.{lam_name}.slot.W2",
                    unit_type="m",
                    scaling_to_P=1,
                    file_name=__file__,
                )
            )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Tooth_Tip_Angle"],
                P_obj_path=f"machine.{lam_name}.slot.H1",
                unit_type="deg",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation


    def add_rule_slotW29(self, is_stator):
        """Create and adapt all the rules related to slotW29 (lam radius,...)
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            A booleen to know, position in lamination
        """

        if is_stator == True:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Number"],
                P_obj_path=f"machine.{lam_name}.slot.Zs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Width"],
                P_obj_path=f"machine.{lam_name}.slot.W0",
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
                        "path": ["[Dimensions]", "FormWound_WedgeInset"],
                        "variable": "y",
                    },
                    {
                        "src": "other",
                        "path": ["[Dimensions]", "Slot_Width"],
                        "variable": "a",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.{lam_name}.slot.W1",
                        "variable": "x",
                    },
                ],
                unit_type="m",
                equation="y+a = x",
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Width"],
                P_obj_path=f"machine.{lam_name}.slot.W2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "FormWound_WedgeDepth"],
                P_obj_path=f"machine.{lam_name}.slot.H0",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "FormWound_WedgeThickness"],
                P_obj_path=f"machine.{lam_name}.slot.H1",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Dimensions]", "Slot_Depth"],
                P_obj_path=f"machine.{lam_name}.slot.H2",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )
    from pyleecan.Classes.RuleSimple import RuleSimple
    from pyleecan.Classes.RuleEquation import RuleEquation
    from pyleecan.Classes.RuleComplex import RuleComplex


    def add_rule_rotor_slotW11_2(self, is_stator):
        """Create and adapt all the rules related to slotW11 (lam radius,...)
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
                other_key_list=["[Dimensions]", "Rotor_Tooth_Width_T"],
                P_obj_path=f"machine.rotor.slot.W3",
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
                other_key_list=["[Dimensions]", "Bar_Corner_Radius[T]"],
                P_obj_path=f"machine.rotor.slot.R1",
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

        if not self.is_P_to_other:
            self.rules_list.append(
                RuleComplex(fct_name="rotor_slotW11_H1", folder="MotorCAD")
            )

            self.rules_list.append(
                RuleEquation(
                    param=[
                        {
                            "src": "other",
                            "path": ["[Dimensions]", "Bar_Depth_[T]"],
                            "variable": "y",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.rotor.slot.H2",
                            "variable": "x",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.rotor.slot.H1",
                            "variable": "a",
                        },
                        {
                            "src": "pyleecan",
                            "path": f"machine.rotor.slot.H0",
                            "variable": "b",
                        },
                    ],
                    unit_type="m",
                    equation="y = b+a+x",
                    file_name=__file__,
                )
            )
