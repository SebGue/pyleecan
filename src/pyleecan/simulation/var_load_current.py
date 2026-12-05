"""Generate a multisimulation with InputCurrent at variable operating point."""

from __future__ import annotations


from pyleecan._core.errors import InputError
from pyleecan._core.functions import SourceFunction
from pyleecan.simulation.input_voltage import InputVoltage
from pyleecan.simulation.param_explorer_set import ParamExplorerSet
from pyleecan.simulation.simulation import Simulation
from pyleecan.simulation.var_load import VarLoad


class VarLoadCurrent(VarLoad):
    """Generate a multisimulation with InputCurrent at variable operating point

    Attributes
    ----------
    """

    def generate_simulation_list(self, ref_simu: Simulation) -> dict:
        """Generate all the simulation for the multi-simulation

        Parameters
        ----------
        self : VarLoadCurrent
            A VarLoadCurrent object
        ref_simu : Simulation
            Reference simulation to copy / update

        Returns
        -------
        multisim_dict : dict
            dictionary containing the simulation and paramexplorer list
        """

        # Get InputCurrent list
        list_input = self.get_input_list(simu=ref_simu)

        multisim_dict = {
            "paramexplorer_list": [],  # Setter's values
            "simulation_list": [],
        }

        # Create ParamExplorerSet
        #   This version uses a single ParamExplorerSet to define the simulation
        #   Other parameters can be stored in a dedicated ParamExplorerSet if needed
        multisim_dict["paramexplorer_list"].append(
            ParamExplorerSet(
                name="InputCurrent",
                symbol="In",
                unit="-",
                setter=SourceFunction(
                    "lambda simu, val: setattr(eval('simu'), 'input', val)"
                ),
                getter=SourceFunction("lambda simu: getattr(eval('simu'), 'input')"),
                value=list_input,
            )
        )

        # Create Simulations 1 per load
        for input_obj in list_input:
            # Generate the simulation
            new_simu = ref_simu.model_copy(deep=True)

            # Edit simulation
            new_simu.input = input_obj
            # Add simulation to the list
            multisim_dict["simulation_list"].append(new_simu)

        return multisim_dict

    def get_elec_datakeeper(
        self, symbol_list: list, is_multi: bool = False, *, simu: Simulation
    ) -> list:
        """
        Generate DataKeepers to store by default results from electric module
        Parameters
        ----------
        self: VarLoadCurrent
            A VarLoadCurrent object
        symbol_list : list
            List of the existing datakeeper (to avoid duplicate)
        is_multi : bool
            True for multi-simulation of multi-simulation
        simu : Simulation
            Simulation of the object
        Returns
        -------
        dk_list: list
            list of DataKeeper
        """

        # The simulation: the parent, or the grandparent (VarSimu in a VarSimu)
        dk_dict = self.get_elec_datakeeper_dict()
        dk_list = []

        if not is_multi:
            quantity_list = ["Id", "Iq"]
            # Add "I0, Phi0" for Async machine
            if isinstance(simu, Simulation) and not simu.machine.is_synchronous():
                quantity_list.extend(["I0", "Phi0"])
            # Add torque if provided in the OP_matrix
            if self.OP_matrix is not None and self.OP_matrix.has_Tem():
                quantity_list.append("Tem_av_ref")

        # Save Id
        if not is_multi:
            for key in quantity_list:
                if key not in symbol_list:
                    dk_list.append(dk_dict[key])

        return dk_list

    def get_input_list(self, *, simu: Simulation):
        """Return a list of InputCurrent to set the Operating point

        Parameters
        ----------
        self : VarLoadCurrent
            A VarLoadCurrent object
        simu : Simulation
            Simulation holding the object

        Returns
        -------
        input_list : list
            List of InputCurrent
        """

        # Check that the object has the correct type
        assert isinstance(simu, Simulation)
        ref_simu = simu
        assert isinstance(ref_simu.input, InputVoltage)

        if self.OP_matrix is None:
            raise InputError(
                "VarLoadCurrent.OP_matrix is not set: give the operating points (set_OP_array)"
            )
        OP_list = self.OP_matrix.get_OP_list()
        N_simu = len(OP_list)

        # Generate initial input_list
        ref_input = ref_simu.input.model_copy(deep=True)
        input_list = [ref_input.model_copy(deep=True) for ii in range(N_simu)]

        # Set default time vector (enforce definition Nt_tot, Nrev)
        if ref_input.Nt_tot is None:
            Nt_tot = len(ref_input.time.get_data())
        else:
            Nt_tot = ref_input.Nt_tot
        Nrev = ref_input.Nrev
        # Update OP according to OP_matrix
        for ii in range(N_simu):
            input_list[ii].OP = OP_list[ii]
            # Edit time vector
            input_list[ii].time = None
            input_list[ii].Nt_tot = Nt_tot
            input_list[ii].Nrev = Nrev

        return input_list
