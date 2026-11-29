import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_volume(self, machine: Machine | None = None) -> float:
    """Compute the volume of the Frame

    Parameters
    ----------
    self : Frame
        A Frame object
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    Vfra: float
        Volume of the Frame [m**3]

    """

    Sfra = self.comp_surface(machine=machine)
    if self.Lfra is None:
        return 0
    else:
        return Sfra * self.Lfra
