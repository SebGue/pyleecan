import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_surface(self, machine: Machine | None = None) -> float:
    """Compute the surface of the Frame including the structural bars

    Parameters
    ----------
    self : FrameBar
        A FrameBar object
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    Sfra: float
        Surface of the Frame [m**2]

    """

    # Outer Frame Surface
    S_ext = (self.Rext**2) * np.pi
    S_int = (self.Rint**2) * np.pi
    S_outer = S_ext - S_int

    # Bar Surface
    S_bar = self.comp_surface_bar(machine=machine)

    return S_outer + S_bar
