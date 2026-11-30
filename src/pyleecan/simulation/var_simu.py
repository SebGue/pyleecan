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
