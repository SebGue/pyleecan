import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_parameters(self, machine: Machine | None = None) -> None:
    """Compute and set the parameter attributes of the equivalent electrical circuit:
    resistance, skin effect factors and inductance according to OP/T

    Parameters
    ----------
    self : EEC_SCIM
        an EEC_SCIM object
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    # Check that OP and temperature are set
    assert self.OP is not None
    assert self.Tsta is not None
    assert self.Trot is not None

    if self.type_skin_effect:
        # Update skin effect
        self.comp_skin_effect(machine=machine)

    # Compute winding transformation ratios
    if self.K21I is None:
        self.comp_K21(machine=machine)

    # Compute stator winding resistance
    if self.R1 is None:
        self.comp_R1(machine=machine)

    # Compute stator winding inductance
    if self.L1 is None:
        self.comp_L1()

    # Iron loss resistance
    if self.Rfe is None:
        self.Rfe = 1e12  # TODO calculate (or estimate at least)

    # Compute rotor winding resistance
    if self.R2 is None:
        self.comp_R2(machine=machine)

    # Compute rotor winding inductance
    if self.L2 is None:
        self.comp_L2()

    # check if inductances have to be calculated
    if self.Lm_table is None or self.Im_table is None:
        raise Exception("Lm_table and Im_table must be enforced for EEC_SCIM")
