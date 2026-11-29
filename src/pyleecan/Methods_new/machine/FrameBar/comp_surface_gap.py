import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_surface_gap(self, machine: Machine | None = None) -> float:
    """Compute the surface of the Gap between the Frame and outer Lamination

    Parameters
    ----------
    self : FrameBar
        A FrameBar object
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    Sgap: float
        Surface of the Gap [m**2]

    """

    # Surface of the external disk
    S_ext = (self.Rext**2) * np.pi
    # Surface of the internal disk
    S_int = (self.Rint**2) * np.pi
    # Surface of the bars
    S_bar = self.comp_surface_bar(machine=machine)

    Sgap = S_ext - S_int - S_bar

    return Sgap
