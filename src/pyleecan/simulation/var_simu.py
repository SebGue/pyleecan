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
