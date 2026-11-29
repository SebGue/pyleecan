from ....classes_common.functions import SourceFunction
from ....Classes_pydantic.simulation.param_explorer_set import ParamExplorerSet
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.simulation.simulation import Simulation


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
            setter=SourceFunction("lambda simu, val: setattr(eval('simu'), 'input', val)"),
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
