    from ....Classes._check import check_var


    def _set_fct_name(self, value):
        """find the path of a function

        Parameters
        ----------
        self : RuleComplex
            A RuleComplex object
        value : str
            name of file for complex rule

        """

        # Check that value is a str
        check_var("_fct_name", value, "str")

        self._fct_name = value

        # Load the function
        if self._fct_name is not None:
            module = __import__(
                f"pyleecan.Functions.Converter.MotorCAD.{self.fct_name}",
                fromlist=(self.fct_name),
            )
            self.other_to_P = getattr(module, "other_to_P")
            self.P_to_other = getattr(module, "P_to_other")
    def convert_to_other(self, other_dict, machine, other_unit_dict):
        """Selects value in machine and implements it in other_dict

        Parameters
        ----------
        self : RulesComplex
            A RuleComplex object
        other_dict : dict
            dict created from the file to be converted
        machine : Machine
            A pyleecan machine
        other_unit_dict : dict
            dict with unit to make conversion (key: unit family, value: factor)
        """
        other_dict = self.P_to_other(self, machine, other_dict)

        return other_dict
    def convert_to_P(self, other_dict, machine, other_unit_dict):
        """Selects value in other_dict and implements it in machine

        Parameters
        ----------
        self : RulesComplex
            A RuleComplex object
        other_dict : dict
            dict created from the file to be converted
        machine : Machine
            A pyleecan machine
        other_unit_dict : dict
            dict with unit to make conversion (key: unit family, value: factor)
        """
        machine = self.other_to_P(self, machine, other_dict, other_unit_dict)

        return machine
