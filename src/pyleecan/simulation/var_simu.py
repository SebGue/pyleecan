    from ....Functions.Load.import_class import import_class


    class VarSimuError(Exception):
        pass


    def check_param(self):
        """Check VarParamSweep parameters validity"""
        if type(self).__name__ == "VarSimu":
            raise VarSimuError(
                "VarSimu is an abstract class, please create one of its daughters."
            )

        Simulation = import_class("pyleecan.Classes", "Simulation")
        # Check for simulation or VarSimu
        if self.parent is None or not isinstance(self.parent, Simulation):
            raise VarSimuError("VarSimu object must be inside a Simulation object")
    from ....Classes.DataKeeper import DataKeeper
    from ....Functions.Load.import_class import import_class


    def gen_datakeeper_list(self, ref_simu):
        """Generate default DataKeepers according the reference simulation type"""
        datakeeper_list = []

        # To avoid adding twice a DataKeeper
        symbol_list = [dk.symbol for dk in self.datakeeper_list]
        # For multi-simulation of multi-simulation (different DataKeepe<r)
        is_multi = ref_simu.var_simu is not None
        # Dynamic import to avoid loop
        InputCurrent = import_class("pyleecan.Classes", "InputCurrent", "")

        # Save speed
        if not is_multi and "N0" not in symbol_list:
            datakeeper_list.append(
                DataKeeper(
                    name="Speed",
                    symbol="N0",
                    unit="rpm",
                    keeper="lambda output: output.elec.OP.get_N0()",
                )
            )

        # Get default datakeeper
        if ref_simu.elec or isinstance(ref_simu.input, InputCurrent):
            datakeeper_list.extend(self.get_elec_datakeeper(symbol_list, is_multi=is_multi))
        if ref_simu.mag:
            datakeeper_list.extend(self.get_mag_datakeeper(symbol_list, is_multi=is_multi))
        if ref_simu.force:
            datakeeper_list.extend(
                self.get_force_datakeeper(symbol_list, is_multi=is_multi)
            )
        if ref_simu.loss:
            datakeeper_list.extend(self.get_loss_datakeeper(symbol_list, is_multi=is_multi))

        self.datakeeper_list.extend(datakeeper_list)
    from pyleecan.Methods.Simulation.VarSimu.check_param import VarSimuError


    def generate_simulation_list(self, ref_simu=None):
        """Generate all the simulation for the multi-simulation

        Parameters
        ----------
        self : VarSimu
            A VarSimu object
        ref_simu : Simulation
            Reference simulation to copy / update

        Returns
        -------
        multisim_dict : dict
            dictionary containing the simulation and paramexplorer list
        """
        raise VarSimuError(
            "VarSimu is an abstract class, please create one of its daughters."
        )
    from ....Functions.Simulation.VarSimu.get_elec_datakeeper_dict import (
        get_elec_datakeeper_dict,
    )


    def get_elec_datakeeper(self, symbol_list, is_multi=False):
        """Generate DataKeepers to store by default results from electric module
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

        dk_dict = get_elec_datakeeper_dict()
        dk_list = []
        quantity_list = ["Id", "Iq", "Ud", "Uq"]

        # Save Id
        if not is_multi:
            for key in quantity_list:
                if key not in symbol_list:
                    dk_list.append(dk_dict[key])

        return dk_list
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
