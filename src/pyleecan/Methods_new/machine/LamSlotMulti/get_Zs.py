import numpy as np

from ....Classes_pydantic.geometry.circle import Circle
from ....Classes_pydantic.geometry.surf_line import SurfLine
from ....Classes_pydantic.geometry.arc1 import Arc1
from ....Classes_pydantic.geometry.segment import Segment


def get_Zs(self) -> int:
    """Return the number of Slot of the Lamination

    Parameters
    ----------
    self : LamSlotMulti
        a LamSlotMulti object

    Returns
    -------
    Zs : int
        Number of Slot

    """

    return len(self.slot_list)
