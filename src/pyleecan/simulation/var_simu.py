    import numpy as np
    import itertools
    from ....Functions.Simulation.VarSimu.run_multisim_step import run_multisim_step
    from ....Functions.Simulation.VarSimu.log_datakeeper_step_result import (
        log_datakeeper_step_result,
    )
    from ....Functions.Load.import_class import import_class


    def run(self):
        """Run the multi-simulation
        The VarSimu object must be in a Simulation object (and not a VarSimu one)

        Parameters
        ----------
        self : VarSimu
            A VarSimu object
        """

        logger = self.get_logger()
        Output = import_class("pyleecan.Classes", "Output")

        # Check var_simu parameters
        self.check_param()  # Check isinstance(self.parent, Simulation)

        # Get xoutput to store results (created in Simulation.run)
        xoutput = self.parent.parent

        # Create reference simulation
        ref_simu = self.parent.copy()
        ref_simu.var_simu = self.var_simu  # var_simu default is None
        ref_simu.index = None
        ref_simu.layer = self.parent.layer + 1
        # None clean-up
        if xoutput.xoutput_dict is None:
            xoutput.xoutput_dict = dict()

        # Generate simulation list and ParamExplorerValue list
        simu_dict = self.generate_simulation_list(ref_simu)
        # Generate default datakeeper
        self.gen_datakeeper_list(ref_simu)

        # Check if one of the simulation from the list matches the reference one
        ref_simu_index = self.get_ref_simu_index(ref_simu, simu_dict)

        # Fill/initialize input/output parameters
        nb_simu = len(simu_dict["simulation_list"])
        xoutput.nb_simu = nb_simu
        self.nb_simu = nb_simu
        xoutput.paramexplorer_list = simu_dict["paramexplorer_list"]
        simulation_list = simu_dict["simulation_list"]
        if self.is_keep_all_output:
            xoutput.output_list = [None] * self.nb_simu
        keeper_list = list()  # Copy keeper to store results in xoutput and not in simu
        for datakeeper in self.datakeeper_list:
            keeper_list.append(datakeeper.copy())
            xoutput.xoutput_dict[datakeeper.symbol] = keeper_list[-1]
            keeper_list[-1].result = [None] * self.nb_simu

        # Run Reference simulation
        if ref_simu.layer == 2:
            logger.info("    Computing reference simulation for " + self.NAME)
        else:
            logger.info("Computing reference simulation for " + self.NAME)

        if self.NAME == "Parameter Sweep":
            for param in simu_dict["paramexplorer_list"]:
                logger.info(param.get_desc(ref_simu))

        progress = 0  # For progress bar
        nb_simu += 1  # Count reference simulation in progress bar

        # Run the simulation & call DataKeeper and post-proc handling errors
        xoutput_ref = run_multisim_step(
            ref_simu,
            datakeeper_list=keeper_list,  # datakeeper.result will be updated (if needed)
            stop_if_error=True,  # Reference simulation must be correct
            post_keeper_postproc_list=self.post_keeper_postproc_list,
            simu_type=self.NAME,
        )
        # Save reference xoutput (if requested)
        if self.is_keep_all_output:
            if ref_simu_index is None:
                xoutput.xoutput_ref = xoutput_ref
            else:  # Avoid duplicating the XOutput
                xoutput.xoutput_ref_index = ref_simu_index

        progress += 1
        print_progress_bar(nb_simu, progress, ref_simu.layer)

        # Store the Ouput part of the xoutput_ref into the main xoutput
        ref_out_dict = Output.as_dict(xoutput_ref)
        if "simu" in ref_out_dict:  # Avoid erasing original simulation
            ref_out_dict.pop("simu")
        ref_out_dict.pop("__class__")
        for key, value in ref_out_dict.items():
            setattr(xoutput, key, value)

        # Reuse some intermediate results from reference simulation (if requested)
        for ii, simu in enumerate(simulation_list):
            # Log only for first simulation
            self.set_reused_data(
                simu,
                xoutput_ref,
                is_log=ii == 0,
                simu_type=self.NAME,
            )

        # Update the postprocessing list if needed
        if self.pre_keeper_postproc_list is not None:
            # Different post between simu list and ref simu
            for simu in simulation_list:
                simu.postproc_list = self.pre_keeper_postproc_list

        # Execute the simulation list
        for idx, simu_step in enumerate(simulation_list):
            # Display simulation progress
            log_step_simu(
                idx, self.nb_simu, xoutput.paramexplorer_list, logger, simu_step.layer
            )
            simu_step.index = idx
            if idx != ref_simu_index:
                # Run the simulation & call DataKeeper and post-proc handling errors
                xoutput_step = run_multisim_step(
                    simu_step,
                    keeper_list,  # datakeeper.result will be updated (if needed)
                    self.stop_if_error,
                    post_keeper_postproc_list=self.post_keeper_postproc_list,
                    simu_type=self.NAME,
                )
                if self.is_keep_all_output:
                    xoutput.output_list[idx] = xoutput_step
            else:
                if simu_step.layer == 2:
                    logger.info(
                        "    Simulation matches reference one: Skipping computation"
                    )
                else:
                    logger.info("Simulation matches reference one: Skipping computation")
                # Copy results from reference
                for keeper in keeper_list:
                    keeper.result[idx] = keeper.result_ref
                if self.is_keep_all_output:
                    xoutput.output_list[idx] = xoutput_ref
                # Print DataKeeper content
                log_datakeeper_step_result(simu_step, keeper_list, idx, self.NAME)
            progress += 1
            print_progress_bar(nb_simu, progress, simu_step.layer)

        # Running postprocessings
        if self.postproc_list:
            logger.info("Running " + self.NAME + " postprocessings...")
            for postproc in self.postproc_list:
                postproc.run(xoutput)


    def log_step_simu(index, nb_simu, paramexplorer_list, logger, layer):
        """Add in the log some information about the simulation about to run
        Ex: "Running simulation 3/4 with Id=-135.41881, Iq=113.62987"

        Parameters
        ----------
        index : int
            Index of the simulation about to run
        nb_simu : int
            Total number of simulation to run
        paramexplorer_list : list
            List of ParamExplorer to get the modification of the simu
        logger : Logger
            Logger to use (info)
        """

        if layer == 2:
            msg = "    "
        else:
            msg = ""
        InputCurrent = import_class("pyleecan.Classes", "InputCurrent")
        InputVoltage = import_class("pyleecan.Classes", "InputVoltage")
        msg += "Running simulation " + str(index + 1) + "/" + str(nb_simu) + " with "
        for param_exp in paramexplorer_list:
            value = param_exp.get_value()[index]
            if isinstance(value, InputCurrent):
                msg += "N0=" + format(value.OP.N0, ".6g") + " [rpm]"
                msg += ", Id=" + format(value.OP.Id_ref, ".4g") + " [Arms]"
                msg += ", Iq=" + format(value.OP.Iq_ref, ".4g") + " [Arms], "
            elif isinstance(value, InputVoltage):
                msg += "N0=" + format(value.OP.N0, ".6g") + " [rpm]"
                msg += ", U0=" + format(value.OP.U0_ref, ".4g") + " [Vrms]"
                msg += ", UPhi0=" + format(value.OP.UPhi0_ref, ".4g") + " [rad], "
                if value.OP.slip_ref is not None:
                    msg += ", slip=" + format(value.OP.slip_ref, ".4g") + " [-], "
            elif isinstance(value, (list, np.ndarray)):
                msg += param_exp.symbol
                msg += "="
                msg += format(value)
                msg += ", "
            else:
                try:
                    data_str = format(value, ".8g")
                except:
                    data_str = "'NA'"
                msg += param_exp.symbol
                msg += "="
                msg += data_str
                msg += ", "
        msg = msg[:-2]
        logger.info(msg)


    def print_progress_bar(Nsimu, index, layer):
        """Print the progress bar
        Ex: "[=========================                         ]  50%"

        Parameters
        ----------
        Nsimu : int
            Total number of simulation
        index : int
            Index of the simulation about to run
        """
        if layer == 2:
            msg = "               "
        else:
            msg = ""
        print(
            "\r"
            + msg
            + "["
            + "=" * (50 * index // (Nsimu))
            + " " * (50 - ((50 * index) // (Nsimu)))
            + "] {:3d}%".format(((100 * index) // (Nsimu)))
        )
    from ....Classes.MagFEMM import MagFEMM
    from ....Classes.ElecLUTdq import ElecLUTdq


    def set_reused_data(self, simu, output, is_log=True, simu_type="VarSimu"):
        """Resuse some data from the reference simulation to skip computation

        Parameters
        ----------
        self : VarSimu
            a VarSimu object
        simu : Simulation
            The simulation to update
        output : Output
            Output from the reference simulation to enforce
        is_log : bool
            True to log the changes
        simu_type : str
            Name of the multi-simulation kind
        """

        if simu.layer == 2:
            TAB = "    "
        else:
            TAB = ""

        if self.is_reuse_femm_file and isinstance(simu.mag, MagFEMM):
            if is_log:
                self.get_logger().info(
                    TAB
                    + simu_type
                    + ": Using same FEMM file for all simulations ("
                    + output.mag.internal.FEMM_dict["path_save"]
                    + ")"
                )
            simu.mag.import_file = output.mag.internal.FEMM_dict["path_save"]
            simu.mag.FEMM_dict_enforced = output.mag.internal.FEMM_dict

        if self.is_reuse_LUT and isinstance(simu.elec, ElecLUTdq):
            if is_log:
                self.get_logger().info(
                    TAB + simu_type + ": Using same LUT for all simulations"
                )
            simu.elec.LUT_enforced = output.simu.elec.LUT_enforced
    from logging import WARNING

    from ....Functions.Simulation.VarSimu.log_datakeeper_step_result import (
        log_datakeeper_step_result,
    )
    from ....loggers import CONSOLE_LEVEL


    def run_multisim_step(
        simulation,
        datakeeper_list,
        stop_if_error,
        post_keeper_postproc_list=None,
        simu_type=None,
    ):
        """Execute a simulation step of a multi-simulation and run datakeepers

        Parameters
        ----------
        simulation: Simulation
            Simulation to run
        datakeeper_list
            List of datakeeper to run and update results
        stop_if_error: bool
            True: Raises an error if the simulation fails
        post_keeper_postproc_list : list
            list of postprocessing to run after the datakeeper
        simu_type : str
            To adapt the text ex: "Variable Load Results"
        """
        # Change console logger level from a specific layer (if requested)
        if (
            simulation.layer_log_warn is not None
            and simulation.layer >= simulation.layer_log_warn
        ):
            simulation.get_logger().handlers[0].level = WARNING

        # Run the simulation with/without error handling
        if stop_if_error:
            is_error = False
            result = simulation.run()
        else:
            try:
                result = simulation.run()
                is_error = False
            except Exception as err:
                print(err)
                is_error = True
                result = None

        # Revert logger level
        simulation.get_logger().handlers[0].level = CONSOLE_LEVEL

        # Datakeepers
        index = simulation.index
        if is_error:  # Execute error_keeper
            for datakeeper in datakeeper_list:
                if datakeeper.error_keeper is None:
                    value = None
                else:
                    value = datakeeper.error_keeper(simulation)
                if simulation.index is None:  # index == None => ref simu
                    datakeeper.result_ref = value
                else:
                    datakeeper.result[index] = value
        else:  # Execute Normal DataKeeper
            for datakeeper in datakeeper_list:
                # Run and store Datakeeper
                try:
                    value = datakeeper.keeper(result)
                except Exception as e:
                    simulation.get_logger().error(
                        "ERROR while calling DataKeeper "
                        + datakeeper.name
                        + " for simulation "
                        + str(index)
                        + ":\n"
                        + str(e)
                    )
                    if stop_if_error:
                        raise e
                    value = datakeeper.error_keeper(simulation)
                if simulation.index is None:  # index == None => ref simu
                    datakeeper.result_ref = value
                else:
                    datakeeper.result[index] = value
            log_datakeeper_step_result(simulation, datakeeper_list, index, simu_type)

            # Run Post datakeeper post-processings
            if post_keeper_postproc_list is not None:
                for postproc in post_keeper_postproc_list:
                    postproc.run(result)
        return result
    from ....Classes.DataKeeper import DataKeeper


    def get_elec_datakeeper_dict():
        """Generate DataKeepers to store by default results from input/electric module
        Returns
        -------
        dk_dict: dict
            dict of DataKeeper for input/electric module
        """

        dk_dict = dict()

        dk_dict["Id"] = DataKeeper(
            name="Stator current along d-axis",
            physic="elec",
            symbol="Id",
            unit="Arms",
            keeper="lambda output: output.elec.OP.get_Id_Iq()['Id']",
        )

        dk_dict["Iq"] = DataKeeper(
            name="Stator current along q-axis",
            physic="elec",
            symbol="Iq",
            unit="Arms",
            keeper="lambda output: output.elec.OP.get_Id_Iq()['Iq']",
        )

        dk_dict["Ud"] = DataKeeper(
            name="Stator voltage along d-axis",
            symbol="Ud",
            unit="Vrms",
            keeper="lambda output: output.elec.OP.get_Ud_Uq()['Ud']",
        )

        dk_dict["Uq"] = DataKeeper(
            name="Stator voltage along q-axis",
            symbol="Uq",
            unit="Vrms",
            keeper="lambda output: output.elec.OP.get_Ud_Uq()['Uq']",
        )

        dk_dict["I0"] = DataKeeper(
            name="Stator current rms amplitude",
            symbol="I0",
            unit="Arms",
            keeper="lambda output: output.elec.OP.get_I0_Phi0()['I0']",
        )

        dk_dict["Phi0"] = DataKeeper(
            name="Stator current phase",
            symbol="Phi0",
            unit="rad",
            keeper="lambda output: output.elec.OP.get_I0_Phi0()['Phi0']",
        )

        dk_dict["U0"] = DataKeeper(
            name="Stator voltage rms amplitude",
            symbol="U0",
            unit="Vrms",
            keeper="lambda output: output.elec.OP.get_U0_UPhi0()['U0']",
        )

        dk_dict["UPhi0"] = DataKeeper(
            name="Stator voltage phase",
            symbol="UPhi0",
            unit="rad",
            keeper="lambda output: output.elec.OP.get_U0_UPhi0()['UPhi0']",
        )

        dk_dict["slip"] = DataKeeper(
            name="Rotor mechanical slip",
            symbol="slip",
            unit="-",
            keeper="lambda output: output.elec.OP.get_slip()",
        )

        dk_dict["Tem_av_ref"] = DataKeeper(
            name="Reference Average Torque",
            symbol="Tem_av_ref",
            unit="N.m",
            keeper="lambda output: output.elec.OP.Tem_av_ref",
        )

        dk_dict["Tem_av_elec"] = DataKeeper(
            name="Average Torque from EEC",
            symbol="Tem_av_elec",
            unit="N.m",
            keeper="lambda output: output.elec.Tem_av",
        )

        return dk_dict
    from logging import getLogger

    from numpy import max as np_max
    from numpy import min as np_min
    from numpy import ndarray

    from ....Classes.Data import Data
    from ....Classes.VectorField import VectorField


    def log_datakeeper_step_result(simulation, datakeeper_list, index, simu_type):
        """Log the content of the datakeeper for the step index (if index=None, use reference)"""
        if simulation.layer == 2:
            msg = "    "
        else:
            msg = ""
        if simu_type is not None:
            msg += simu_type + " "
        if simulation.index is None:
            msg += "Reference "
        msg += "Results: "
        for datakeeper in datakeeper_list:
            if index is None:
                value = datakeeper.result_ref
            else:
                value = datakeeper.result[index]
            # Format log
            if isinstance(value, ndarray):
                msg += (
                    datakeeper.symbol
                    + "=array(min="
                    + format(np_min(value), ".4g")
                    + ",max="
                    + format(np_max(value), ".4g")
                    + ")"
                )
            elif isinstance(value, list):
                msg += (
                    datakeeper.symbol
                    + "=list(min="
                    + format(np_min(value), ".4g")
                    + ",max="
                    + format(np_max(value), ".4g")
                    + ")"
                )
            elif isinstance(value, Data) or isinstance(value, VectorField):
                msg += datakeeper.symbol + "=" + type(value).__name__
            elif value is None:
                pass
                # msg += datakeeper.symbol + "=None"
            else:
                msg += datakeeper.symbol + "=" + format(value, ".4g")
            if value is not None:
                if datakeeper.unit is not None:
                    msg += " [" + datakeeper.unit + "], "
                else:
                    msg += ", "
        msg = msg[:-2]

        # Get logger of the main simulation in parallel mode
        if simulation.logger_name[0:8] == "Parallel":
            log = getLogger(simulation.logger_name[9:])
        else:
            log = simulation.get_logger()
        log.info(msg)
