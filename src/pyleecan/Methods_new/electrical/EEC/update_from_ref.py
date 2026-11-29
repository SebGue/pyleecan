from . import AbstractClassError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine
    from ....Classes_pydantic.output.lut_dq import LUTdq


def update_from_ref(self, LUT_ref: LUTdq, machine: Machine | None = None):
    """Compute and set the parameter attributes of the EEC from a reference LUT

    Parameters
    ----------
    self : EEC
        an EEC object
    LUT_ref : LUTdq
        a LUTdq object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    raise AbstractClassError(
        "EEC is an abstract class, please create one of its daughters."
    )
