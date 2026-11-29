from . import AbstractClassError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_parameters(self, machine: Machine | None = None):
    """Compute and set the parameter attributes of the EEC that are not set.

    Parameters
    ----------
    self : EEC
        an EEC object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    raise AbstractClassError(
        "EEC is an abstract class, please create one of its daughters."
    )
