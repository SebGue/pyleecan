# v2
# Experimental pydantic model generated from Generator/ClassesRef/Simulation/VarLoadVoltage.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pyleecan.classes_common.functions import SourceFunction
from pyleecan.classes_common.parents import ancestor_with, container_or_parent
from pyleecan.Classes_pydantic.simulation.input_voltage import InputVoltage
from pyleecan.Classes_pydantic.simulation.param_explorer_set import ParamExplorerSet
from pyleecan.Classes_pydantic.simulation.simulation import Simulation
from pyleecan.Classes_pydantic.simulation.var_load import VarLoad

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.simulation.simulation import Simulation


class VarLoadVoltage(VarLoad):
    """Generate a multisimulation with InputVoltage at variable operating point

    Attributes
    ----------
    """

    _package: ClassVar[str] = "Simulation"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Simulation.VarLoadVoltage.generate_simulation_list
    def generate_simulation_list(self, ref_simu: Simulation) -> dict:
        """Generate all the simulation for the multi-simulation

        Parameters
        ----------
        self : VarLoadVoltage
            A VarLoadVoltage object
        ref_simu : Simulation
            Reference simulation to copy / update

        Returns
        -------
        multisim_dict : dict
            dictionary containing the simulation and paramexplorer list
        """

        # Get InputCurrent list
        list_input = self.get_input_list()

        multisim_dict = {
            "paramexplorer_list": [],  # Setter's values
            "simulation_list": [],
        }

        # Create ParamExplorerSet
        #   This version uses a single ParamExplorerSet to define the simulation
        #   Other parameters can be stored in a dedicated ParamExplorerSet if needed
        multisim_dict["paramexplorer_list"].append(
            ParamExplorerSet(
                name="InputVoltage",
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
            new_simu = ref_simu.copy()

            # Edit simulation
            new_simu.input = input_obj
            # Add simulation to the list
            multisim_dict["simulation_list"].append(new_simu)

        return multisim_dict

    # Inlined from Methods.Simulation.VarLoadVoltage.get_elec_datakeeper
    def get_elec_datakeeper(
        self, symbol_list: list, is_multi: bool = False, simu: Simulation | None = None
    ) -> list:
        """Generate DataKeepers to store by default results from electric module
        Parameters
        ----------
        self: VarLoadVoltage
            A VarLoadVoltage object
        symbol_list : list
            List of the existing datakeeper (to avoid duplicate)
        is_multi : bool
            True for multi-simulation of multi-simulation
        simu : Simulation, optional
            Simulation of the object (default: the parent, or its parent for a
            multi-simulation of multi-simulation)
        Returns
        -------
        dk_list: list
            list of DataKeeper
        """

        # The simulation: the parent, or the grandparent (VarSimu in a VarSimu)
        simu = ancestor_with(self, "machine", simu, "simu")
        dk_dict = self.get_elec_datakeeper_dict()
        dk_list = []

        if not is_multi:
            quantity_list = ["Ud", "Uq"]
            # Add "U0", "UPhi0" for Async machine
            if isinstance(simu, Simulation) and not simu.machine.is_synchronous():
                quantity_list.extend(["U0", "UPhi0"])
            # Add slip if provided in the OP_matrix
            if self.OP_matrix is not None and self.OP_matrix.has_slip():
                quantity_list.append("slip")
            # Add torque if provided in the OP_matrix
            if self.OP_matrix is not None and self.OP_matrix.has_Tem():
                quantity_list.append("Tem_av_ref")

        # Save Id
        if not is_multi:
            for key in quantity_list:
                if key not in symbol_list:
                    dk_list.append(dk_dict[key])

        return dk_list

    # Inlined from Methods.Simulation.VarLoadVoltage.get_input_list
    def get_input_list(self, simu: Simulation | None = None):
        """Return a list of InputVoltage to set the Operating point

        Parameters
        ----------
        self : VarLoadVoltage
            A VarLoadVoltage object
        simu : Simulation, optional
            Simulation holding the object (default: the parent)
        """
        simu = container_or_parent(self, simu, "simu")

        # Check that the object has the correct type
        assert isinstance(simu, Simulation)
        ref_simu = simu
        assert isinstance(ref_simu.input, InputVoltage)

        OP_list = self.OP_matrix.get_OP_list()
        N_simu = len(OP_list)

        # Generate initial input_list
        ref_input = ref_simu.input.copy()
        input_list = [ref_input.copy() for ii in range(N_simu)]

        # Set default time vector (enforce definition Nt_tot, Nrev)
        if ref_input.Nt_tot is None:
            Nt_tot = len(ref_input.time.get_data())
        else:
            Nt_tot = ref_input.Nt_tot

        # Update OP according to OP_matrix
        for ii in range(N_simu):
            input_list[ii].OP = OP_list[ii]
            # Edit time vector
            input_list[ii].time = None
            input_list[ii].Nt_tot = Nt_tot
            input_list[ii].Nrev = ref_input.Nrev

        return input_list
