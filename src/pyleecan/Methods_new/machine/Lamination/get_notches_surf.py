from ....Functions_pydantic.utils.labels import NOTCH_LAB, YSNR_LAB, YSNL_LAB
from ....Classes_pydantic.machine.notch_even_dist import NotchEvenDist
from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.surf_line import SurfLine
from ....Functions_pydantic.utils.labels import DRAW_PROP_LAB, BOUNDARY_PROP_LAB

import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def get_notches_surf(self, sym: int, machine: Machine | None = None):
    """Return the list of surfaces for notches

    Parameters
    ----------
    self : Lamination
        A Lamination object
    sym : int
        Symmetry factor (1= full machine, 2= half of the machine...)
    machine : Machine, optional
        Machine holding the lamination (default: the parent)

    Return
    ------
    surf_list : list
        list of surfaces needed for the notches
    """

    from ....Classes_pydantic.slot.hole import Hole
    if self.notch is None:
        self.notch = list()

    # Get all the notch on the bore radius
    notch_list = [notch for notch in self.notch if notch.notch_shape.is_bore]
    if len(notch_list) == 0:
        return list()

    surf_list = list()
    for ii, notch in enumerate(notch_list):
        # Method used for symetry (for now) so only NotchEvenDist
        assert isinstance(notch, NotchEvenDist)
        if notch.has_key():
            continue  # Key surface overlap closing surface
        # Get the original surface
        Nsurf = notch.notch_shape.get_surface(lam=self)
        Nsurf.label = self.get_label(machine=machine) + "_" + NOTCH_LAB + "_R" + str(ii) + "-T0-S0"
        Nsurf.rotate(angle=notch.alpha)
        # Label definition
        BC_prop_right = self.get_label(machine=machine) + "_" + YSNR_LAB
        BC_prop_left = self.get_label(machine=machine) + "_" + YSNL_LAB
        # Generate all the surfaces (handle cut on sym axis)
        surf_list.extend(
            Hole.transform_hole_surf(
                hole_surf_list=[Nsurf],
                Zh=notch.notch_shape.Zs,
                sym=sym,
                alpha=0,
                delta=0,
                is_split=True,
                BC_prop_right=BC_prop_right,
                BC_prop_left=BC_prop_left,
            )
        )

    return surf_list
