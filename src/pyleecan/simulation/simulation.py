    from ....loggers import gen_logger_config_dict, DEFAULT_LOG_NAME
    from logging.config import dictConfig
    from os.path import join


    def init_logger(self, output):
        """Create all the logger for the simulation

        Parameters
        ----------
        self : Simulation
            A Simulation object
        output : XOuput
            XOutput or Output object
        """

        if self.name in [None, ""]:
            log_name = DEFAULT_LOG_NAME
        else:
            log_name = self.name

        if self.layer == 0:  # Create logger only once for top simulation
            log_dict = gen_logger_config_dict(log_name)

            # Update log file
            log_path = join(output.get_path_result(), log_name + ".log")
            log_dict["handlers"]["file_handler"]["filename"] = log_path
            # Create the loggers
            dictConfig(log_dict)

        # Set the logger in the simulation
        self.logger_name = log_name
        self.machine.logger_name = log_name + ".Machine"
        if self.elec is not None:
            self.elec.logger_name = log_name + ".Electrical"
        if self.mag is not None:
            self.mag.logger_name = log_name + ".Magnetics"
        if self.force is not None:
            self.force.logger_name = log_name + ".Force"
        if self.struct is not None:
            self.struct.logger_name = log_name + ".Structural"
        # Set the logger in the Output
        output.logger_name = log_name
        output.elec.logger_name = log_name + ".Electrical"
        output.mag.logger_name = log_name + ".Magnetics"
        output.force.logger_name = log_name + ".Force"
        output.struct.logger_name = log_name + ".Structural"

        if self.layer == 0:
            # Display start of top simulation
            msg = "Starting running simulation"
            if self.name not in ["", None]:
                msg += " " + self.name
            if self.machine.name not in ["", None]:
                msg += " (machine=" + self.machine.name + ")"
            self.get_logger().debug("###################################")
            self.get_logger().info(msg)
    def run(self):
        """Run the simulation and optionnaly its multisimulation

        Returns
        -------
        output: Output
            Contains simulation results
        """
        # In-function import to avoid ImportError
        from ....Classes.XOutput import XOutput
        from ....Classes.Output import Output

        if self.layer is None:
            self.layer = 0  # Top simulation

        # Multi-simulation
        if self.var_simu is not None:
            # make sure simulation output is of class XOutput
            if self.parent is None:
                results = XOutput(simu=self)
            else:
                if not isinstance(self.parent, XOutput):
                    msg = (
                        "Simulation.run: A multisimulation has been defined, "
                        + "type XOutput expected for simu.parent, "
                        + f"got {type(self.parent).__name__}. "
                        + "Setting new parent XOutput for simu."
                    )
                    self.get_logger().warning(msg)
                    results = XOutput(simu=self)
                else:
                    results = self.parent

            # Logger setup
            self.init_logger(results)

            # Compute the multisimulation
            self.var_simu.run()

        # 'normal' simulation
        else:
            # Output initialization
            if self.parent is None:
                results = Output(simu=self)
            else:
                results = self.parent

            # Logger setup
            self.init_logger(results)

            # Compute the simulation
            self.run_single()

        if self.index is None and self.layer == 0:
            msg = "End of simulation"
            if self.name not in ["", None]:
                msg += " " + self.name
            self.get_logger().info(msg)
        return results
