from ....Classes_pydantic.machine.frame import Frame

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def build_geometry(self, sym: int = 1, alpha: float = 0, delta: complex = 0, machine: Machine | None = None) -> list:
    """Build the geometry of the Frame with structural Bars

    Parameters
    ----------
    self : FrameBar
        FrameBar Object
    sym : int
        symmetry factor (1= full machine, 2= half of the machine...)
    alpha : float
        Angle for rotation [rad]
    delta : complex
        Complex value for translation
    machine : Machine, optional
        Machine holding the frame (used by FrameBar: the outer lamination)

    Returns
    -------
    surf_list : list
        list of surface

    """

    # Build Frame Geometry
    surf_list_frame = Frame.build_geometry(self, sym, alpha, delta)
    # Build Bar Geometry
    surf_list_bar = self.build_geometry_bar(sym, alpha, delta, machine=machine)

    surf_list = surf_list_frame + surf_list_bar
    return surf_list
