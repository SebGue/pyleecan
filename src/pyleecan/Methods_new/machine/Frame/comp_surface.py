import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_surface(self, machine: Machine | None = None) -> float:
    """Compute the surface of the Frame

    Parameters
    ----------
    self : Frame
        A Frame object
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    Sfra: float
        Surface of the Frame [m**2]

    """

    # Surface of the external disk
    S_ext = (self.Rext**2) * np.pi
    # Surface of the internal disk
    S_int = (self.Rint**2) * np.pi

    return S_ext - S_int
