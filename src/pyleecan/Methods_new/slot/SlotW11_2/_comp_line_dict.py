from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.arc1 import Arc1
from ....Classes_pydantic.geometry.arc3 import Arc3
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def _comp_line_dict(self, lam: Lamination | Notch | None = None) -> dict:
    """Define a dictionnary of the lines to draw the slot
    If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

    Parameters
    ----------
    self : SlotW11_2
        A SlotW11_2 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    line_dict: dict
        Dictionnary of the slot lines (key: line name, value: line object)
    """

    point_dict = self._comp_point_coordinate(lam=lam)
    Z1 = point_dict["Z1"]
    Z2 = point_dict["Z2"]
    Z3 = point_dict["Z3"]
    Z4 = point_dict["Z4"]
    Z5 = point_dict["Z5"]
    Z6 = point_dict["Z6"]
    Z7 = point_dict["Z7"]
    Z8 = point_dict["Z8"]
    Z9 = point_dict["Z9"]
    Z10 = point_dict["Z10"]

    if self.is_outwards(lam=lam):
        rot_sign = 1  # Rotation direction for Arc1
    else:  # inward slot
        rot_sign = -1  # Rotation direction for Arc1

    # Creation of curve
    line_dict = dict()
    if self.H0 > 0:
        line_dict["1-2"] = Segment(begin=Z1, end=Z2)
    else:
        line_dict["1-2"] = None

    H1 = self.get_H1(lam=lam)
    if H1 == 0 and self.W1 == self.W0:
        line_dict["2-3"] = None
    else:
        line_dict["2-3"] = Segment(begin=Z2, end=Z3)
    line_dict["3-4"] = Segment(begin=Z3, end=Z4)

    if self.R1 * 2 < self.W2:
        line_dict["4-5"] = Arc1(
            begin=Z4, end=Z5, radius=rot_sign * self.R1, is_trigo_direction=self.is_outwards(lam=lam)
        )
        line_dict["5-6"] = Segment(begin=Z5, end=Z6)
        line_dict["6-7"] = Arc1(
            begin=Z6, end=Z7, radius=rot_sign * self.R1, is_trigo_direction=self.is_outwards(lam=lam)
        )
    else:
        line_dict["4-5"] = None
        line_dict["5-6"] = Arc3(begin=Z4, end=Z7, is_trigo_direction=self.is_outwards(lam=lam))
        line_dict["6-7"] = None

    line_dict["7-8"] = Segment(begin=Z7, end=Z8)
    if H1 == 0 and self.W1 == self.W0:
        line_dict["8-9"] = None
    else:
        line_dict["8-9"] = Segment(begin=Z8, end=Z9)

    if self.H0 > 0:
        line_dict["9-10"] = Segment(begin=Z9, end=Z10)
    else:
        line_dict["9-10"] = None

    # Closing Arc
    line_dict["10-1"] = Arc1(begin=Z10, end=Z1, radius=-self.get_Rbo(lam=lam), is_trigo_direction=False)

    # Closing Active part
    line_dict["3-8"] = Segment(begin=Z3, end=Z8)
    line_dict["8-3"] = Segment(begin=Z8, end=Z3)
    line_dict["9-2"] = Segment(begin=Z9, end=Z2)

    return line_dict
