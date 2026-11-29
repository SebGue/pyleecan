from typing import TYPE_CHECKING
from ....classes_common.parents import ancestor_with
from ....classes_common.logger_context import get_logger
import numpy as np
from ....Classes_pydantic.simulation.op_matrix import OPMatrix


if TYPE_CHECKING:
    from ....Classes_pydantic.simulation.simulation import Simulation


def set_OP_array(
    self,
    OP_matrix: np.ndarray,
    *arg_list,
    is_update_input: bool = True,
    input_index: int = 0,
    simu: Simulation | None = None,
) -> None:
    """Set the OP_matrix and update the input if needed
    (To make sure that ref simu is in the OP_matrix)
    Ex: set_OP_array(OP_matrix, "N0", "Iq", "Iq", "Tem")

    Parameters
    ----------
    self : VarLoad
        A VarLoad object
    OP_matrix : ndarray
        OP_matrix to set
    *arg_list : several str
        To specify the OP_matrix column ("N0", "Id", "Iq"...)
    is_update_input : bool
        True to update the input
    input_index : int
        Index of the OP from the OP_matrix to set in the input (if is_update_input)
    simu : Simulation, optional
        Simulation holding the input (default: the parent, or its parent)
    """

    if isinstance(OP_matrix, np.ndarray):
        self.OP_matrix = OPMatrix()
        self.OP_matrix.set_OP_array(OP_matrix, *arg_list)
    else:
        self.OP_matrix = OP_matrix

    if not is_update_input or OP_matrix is None:
        return

    # The simulation holding the input: the parent, or its parent
    simu = ancestor_with(self, "input", simu, "simu")
    Sinput = simu.input if simu is not None else None
    if Sinput is None:
        get_logger(self).warning("Can't find input when setting OP_matrix")
        return

    # Set the input OP
    if input_index >= self.OP_matrix.get_N_OP():
        get_logger(self).warning(
            "Index "
            + str(input_index)
            + " is not in the OP_matrix with "
            + str(self.OP_matrix.get_N_OP())
            + " OP(s)"
        )
        input_index = 0
    Sinput.OP = self.OP_matrix.get_OP(input_index)
