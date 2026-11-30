    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_condtype12(self, is_stator):
        """Create and adapt all the rules related to condtype12
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            True slot is in stator, False slot is in rotor
        """
        # definie the correct position in rotor or in stator
        if is_stator:
            lam_name = "stator"
        else:
            lam_name = "rotor"

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "NumberStrandsHand"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Nwppc",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Winding_Design]", "Copper_Diameter"],
                P_obj_path=f"machine.{lam_name}.winding.conductor.Wwire",
                unit_type="m",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        # Not implemented
        """
        self.rules_list.append(
            RuleEquation(
                param=[
                    {
                        "src": "other",
                        "path": ["[Winding_Design]", "Copper_Diameter"],
                        "variable": "y",
                    },
                    {
                        "src": "other",
                        "path": ["[Winding_Design]", "Wire_Diameter"],
                        "variable": "b",
                    },
                    {
                        "src": "pyleecan",
                        "path": f"machine.{lam_name}.winding.conductor.Wins_wire",
                        "variable": "x",
                    },
                ],
                unit_type="m",
                equation="y/2 + b/2 = x",
                file_name=__file__,
            )
        )
        """
        self.rules_list.append(
            RuleComplex(fct_name="end_winding_lenght", folder="MotorCAD")
        )
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_rotor_bar(self, is_stator):
        """Create and adapt all the rules related to condtype12
        Extend rules_list within Converter object

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        is_stator : Bool
            True slot is in stator, False slot is in rotor
        """
        # definie the correct position in rotor or in stator
        if is_stator:
            raise KeyError("Those rules are for rotor slot only")

        self.rules_list.append(RuleComplex(fct_name="rotor_bar", folder="MotorCAD"))
    from ......Classes.RuleSimple import RuleSimple
    from ......Classes.RuleEquation import RuleEquation
    from ......Classes.RuleComplex import RuleComplex


    def add_rule_winding(self, is_stator):
        """Create and adapt all the rules related to winding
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

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "MagPhases"],
                P_obj_path=f"machine.{lam_name}.winding.qs",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "MagTurnsConductor"],
                P_obj_path=f"machine.{lam_name}.winding.Ntcoil",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "MagThrow"],
                P_obj_path=f"machine.{lam_name}.winding.coil_pitch",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleSimple(
                other_key_list=["[Magnetics]", "ParallelPaths"],
                P_obj_path=f"machine.{lam_name}.winding.Npcp",
                unit_type="",
                scaling_to_P=1,
                file_name=__file__,
            )
        )

        self.rules_list.append(
            RuleComplex(
                fct_name="winding_layer",
                folder="MotorCAD",
                param_dict={is_stator: lam_name},
            )
        )
    def select_SIPMSM_machine_dimension(self):
        """select the correct rule for machine dimension
        if the slot is in surface conversion to machine dimension is different

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        """
        if self.is_P_to_other:
            magnet_name = type(self.machine.rotor.slot).__name__
            if (
                magnet_name in ["SlotM11", "SlotM13", "SlotM15"]
                and self.machine.rotor.slot.H0 == 0
            ):
                self.add_rule_machine_dimension_surface_magnet()
            else:
                # "HoleM62"
                # "HoleM63"
                # "HoleM52"
                # "HoleM60"
                # "HoleM57"
                # "HoleM61"
                self.add_rule_machine_dimension()

        else:
            magnet_name = self.other_dict["[Design_Options]"]["BPM_Rotor"]
            if magnet_name in [
                "Surface_Radial",
                "Surface_Parallel",
                "Surface_Breadloaf",
            ]:
                self.add_rule_machine_dimension_surface_magnet()
            else:
                # "Embedded_Parallel"
                # "Embedded_Radial"
                # "Embedded_Breadleaof"
                # "Interior_Flat(simple)"
                # "Interior_Flat(web)"
                # "Interior_V(simple)"
                # "Interior_V(web)"
                # "Interior_U-Shape"

                self.add_rule_machine_dimension()
