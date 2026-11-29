import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_mass(self, machine: Machine | None = None) -> float:
    """Compute the mass of the Frame

    Parameters
    ----------
    self : Frame
        A Frame object
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    Mfra: float
        Mass of the Frame [kg]

    """

    Vfra = self.comp_volume(machine=machine)

    # Mass computation
    if Vfra == 0:
        return 0
    else:
        return Vfra * self.mat_type.struct.rho
