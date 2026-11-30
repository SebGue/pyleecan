    from ....Classes.DataKeeper import DataKeeper


    def get_force_datakeeper(self, symbol_list, is_multi=False):
        """
        Generate DataKeepers to store by default results from force module

        Parameters
        ----------
        self: VarLoad
            A VarLoad object
        symbol_list : list
            List of the existing datakeeper (to avoid duplicate)
        is_multi : bool
            True for multi-simulation of multi-simulation

        Returns
        -------
        dk_list: list
            list of DataKeeper
        """
        dk_list = []

        return dk_list
    from ....Classes.DataKeeper import DataKeeper


    def get_loss_datakeeper(self, symbol_list, is_multi=False):
        """Generate DataKeepers to store by default results from loss module

        Parameters
        ----------
        self: VarLoad
            A VarLoad object
        symbol_list : list
            List of the existing datakeeper (to avoid duplicate)
        is_multi : bool
            True for multi-simulation of multi-simulation

        Returns
        -------
        dk_list: list
            list of DataKeeper
        """

        dict_loss = {
            "L_{tot}": "overall",
            "L_{sta}": "stator core",
            "L_{joule}": "stator joule",
            "L_{prox}": "stator proximity",
            "L_{rot}": "rotor core",
            "L_{mag}": "rotor magnets",
        }

        dk_list = [
            DataKeeper(
                name="Input power",
                unit="W",
                symbol="P_{in}",
                keeper="lambda output: output.loss.P_in",
                error_keeper="lambda simu: np.nan",
            ),
            DataKeeper(
                name="Output power",
                unit="W",
                symbol="P_{out}",
                keeper="lambda output: output.loss.P_out",
                error_keeper="lambda simu: np.nan",
            ),
            DataKeeper(
                name="Efficiency",
                unit="%",
                symbol="\\eta",
                keeper="lambda output: 100*output.loss.efficiency",
                error_keeper="lambda simu: np.nan",
            ),
        ]

        dk_list.extend(
            [
                DataKeeper(
                    name=group_name + " losses",
                    unit="W",
                    symbol=symb,
                    keeper="lambda output: output.loss.loss_dict['"
                    + str(group_name)
                    + "'].get_loss_scalar(output.elec.OP.felec)",
                    error_keeper="lambda simu: np.nan",
                )
                for symb, group_name in dict_loss.items()
            ]
        )

        dk_list.append(
            DataKeeper(
                name="Mechanical torque",
                unit="Nm",
                symbol="Tmech_{av}",
                keeper="lambda output: output.loss.Tmech_av",
                error_keeper="lambda simu: np.nan",
            )
        )

        return dk_list
    from ....Classes.DataKeeper import DataKeeper


    def get_mag_datakeeper(self, symbol_list, is_multi=False):
        """
        Generate DataKeepers to store by default results from magnetic module

        Parameters
        ----------
        self: VarLoad
            A VarLoad object
        symbol_list : list
            List of the existing datakeeper (to avoid duplicate)
        is_multi : bool
            True for multi-simulation of multi-simulation

        Returns
        -------
        dk_list: list
            list of DataKeeper
        """
        dk_list = []
        error_nan = "lambda simu: np.nan"
        if is_multi:
            # Max Average torque Datakeeper
            if "Max_Tem_av" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Max Average Torque",
                        symbol="Max_Tem_av",
                        unit="N.m",
                        keeper="lambda output: max([val for val in output.xoutput_dict['Tem_av'].result if val is not None]) if output.xoutput_dict['Tem_av'].result[0] is not None else None",
                        error_keeper=error_nan,
                    )
                )
            # Max Peak to Peak Torque ripple
            if "Max_Tem_rip_pp" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Max Peak to Peak Torque ripple",
                        symbol="Max_Tem_rip_pp",
                        unit="N.m",
                        keeper="lambda output: max([val for val in output.xoutput_dict['Tem_rip_pp'].result if val is not None]) if output.xoutput_dict['Tem_rip_pp'].result[0] is not None else None",
                        error_keeper=error_nan,
                    )
                )
            # Max Peak to Peak Torque ripple normalized
            if "Max_Tem_rip_norm" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Max Peak to Peak Torque ripple normalized",
                        symbol="Max_Tem_rip_norm",
                        unit="-",
                        keeper="lambda output: max([val for val in output.xoutput_dict['Tem_rip_norm'].result if val is not None]) if output.xoutput_dict['Tem_rip_norm'].result[0] is not None else None",
                        error_keeper=error_nan,
                    )
                )
        else:
            # Average torque Datakeeper
            if "Tem_av" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Average Torque",
                        symbol="Tem_av",
                        unit="N.m",
                        keeper="lambda out: out.mag.Tem_av",
                        error_keeper=error_nan,
                    )
                )
            # Peak to Peak Torque ripple
            if "Tem_rip_pp" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Peak to Peak Torque ripple",
                        symbol="Tem_rip_pp",
                        unit="N.m",
                        keeper="lambda out: out.mag.Tem_rip_pp",
                        error_keeper=error_nan,
                    )
                )
            # Peak to Peak Torque ripple normalized
            if "Tem_rip_norm" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Peak to Peak Torque ripple normalized",
                        symbol="Tem_rip_norm",
                        unit="-",
                        keeper="lambda out: out.mag.Tem_rip_norm",
                        error_keeper=error_nan,
                    )
                )
            # Output Power Datakeeper
            if "Pem_av" not in symbol_list:
                dk_list.append(
                    DataKeeper(
                        name="Output Power",
                        symbol="Pem_av",
                        unit="W",
                        keeper="lambda out: out.mag.Pem_av",
                        error_keeper=error_nan,
                    )
                )
        return dk_list
    class VarSimuError(Exception):
        pass


    def get_ref_simu_index(self, ref_simu, simu_dict):
        """Get the index of the reference simulation (None if must be computed)

        Parameters
        ----------
        self : VarSimu
            A VarSimu object
        ref_simu : Simulation
            A Simulation object (reference simulation)
        simu_dict : dict
            Dict of simulations

        Returns
        -------
        ref_simu_index : int
            index of the reference simulation (None if must be computed)
        """
        ref_simu_index = None
        for ii, simu in enumerate(simu_dict["simulation_list"]):
            diff_list = simu.compare(ref_simu, name="simu")
            # Remove not meaningfull differences
            if "simu.mag.file_name" in diff_list:
                diff_list.remove("simu.mag.file_name")
            if len(diff_list) == 0:
                ref_simu_index = ii
                break

        return ref_simu_index
