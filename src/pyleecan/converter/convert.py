    from ....Functions.Converter.Utils.ConvertionError import ConvertionError
    from .... import __version__


    def convert_to_other(self, machine):
        """conversion obj machine in dict

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object
        machine : Machine
            A pyleecan machine

        Returns
        ---------
        other_dict : dict
            A dict with the conversion obj machine
        """
        self.machine = machine
        self.is_P_to_other = True
        self.other_dict = {}
        self.rules_list = []

        self.init_other_unit()

        self.get_logger().info(f"Pyleecan version : {__version__}")
        self.get_logger().info("Conversion obj machine into dict")

        # conversion machine in dict
        self.select_machine_rules()

        # conversion rule in dict
        for rule in self.rules_list:
            try:
                self.other_dict = rule.convert_to_other(
                    self.other_dict, self.machine, self.other_unit_dict
                )
            except Exception as e:
                raise ConvertionError(f"Error while running rule {rule.get_name()}:\n{e}")

        self.get_logger().info("End of conversion, dict is create")

        self.get_logger()

        return self.other_dict
    from ....Functions.Converter.Utils.ConvertionError import ConvertionError
    from .... import __version__
    from os import path


    def convert_to_P(self, file_path):
        """Convert a "other" file to a Pyleecan machine

        Parameters
        ----------
        self : Convert
            A Convert object
        file_path : str
            A path to "other" file to convert

        Returns
        ---------
        machine : Machine
            The converted pyleecan machine
        """
        self.is_P_to_other = False  # Select rules direction

        # add log
        self.get_logger().info(f"Pyleecan version : {__version__}")
        self.get_logger().info(f"Path file use to convert : {file_path}")
        # conversion file in dict
        self.get_logger().info("Conversion file .mot into dict")
        self.convert_other_to_dict(file_path)

        # To be sure rules_list is empty
        self.rules_list = []

        self.get_logger().info("Conversion dict into obj machine")

        # conversion dict into machine
        self.select_machine_rules()

        comp = 0
        # rule consersion into obj machine
        for rule in self.rules_list:
            try:
                # Uses polymorphism to choose type rule
                self.machine = rule.convert_to_P(
                    self.other_dict, self.machine, self.other_unit_dict
                )
            except Exception as e:
                self.get_logger().info(f"Error while running rule {rule.get_name()}:\n{e}")
                # raise ConvertionError(f"Error while running rule {rule.get_name()}:\n{e}")
            comp += 1
        # Get machine name from the .mot file name
        # Example :
        #   file_path = \path\to\your\mot\file\SCIM.mot
        #   => self.machine.name = SCIM
        file_name_extension = path.basename(file_path)
        self.machine.name = path.splitext(file_name_extension)[0]

        self.get_logger().info("End of conversion, obj machine is create\n\n\n")

        return self.machine
    def select_IPMSM_rules(self):
        """select step to have rules for motor IPMSM

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        """
        # step for stator
        self.select_LamSlotWind_rules(is_stator=True)

        # step for rotor
        is_stator = False
        self.select_hole_rules(is_stator)
        self.select_lamination_rules(is_stator)
        self.select_skew_rules(is_stator)
    def select_SCIM_rules(self):
        """select step to have rules for motor SCIM

        Parameters
        ----------
        self : ConvertMC
            A ConvertMC object

        """
        # step for stator
        self.select_LamSlotWind_rules(is_stator=True)

        # step for rotor
        is_stator = False
        self.select_slot_rotor_rules(is_stator)
        self.select_bar_rules(is_stator)
        self.select_lamination_rules(is_stator)
        self.select_skew_rules(is_stator)
