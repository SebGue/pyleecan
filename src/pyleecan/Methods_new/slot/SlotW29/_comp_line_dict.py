from ....Classes_pydantic.geometry.segment import Segment
from ....Classes_pydantic.geometry.arc1 import Arc1
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def _comp_line_dict(self, lam: Lamination | Notch | None = None) -> dict:
    """Define a dictionnary of the lines to draw the slot
    If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

    Parameters
    ----------
    self : SlotW29
        A SlotW29 object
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
    Z11 = point_dict["Z11"]
    Z12 = point_dict["Z12"]

    # Creation of curve
    line_dict = dict()
    if self.H0 > 0:
        line_dict["1-2"] = Segment(begin=Z1, end=Z2)
    else:
        line_dict["1-2"] = None

    if self.W0 != self.W1:
        line_dict["2-3"] = Segment(begin=Z2, end=Z3)
    else:
        line_dict["2-3"] = None

    if self.H1 > 0:
        line_dict["3-4"] = Segment(begin=Z3, end=Z4)
    else:
        line_dict["3-4"] = None
    if self.W1 != self.W2:
        line_dict["4-5"] = Segment(begin=Z4, end=Z5)
    else:
        line_dict["4-5"] = None
    line_dict["5-6"] = Segment(begin=Z5, end=Z6)
    line_dict["6-7"] = Segment(begin=Z6, end=Z7)
    line_dict["7-8"] = Segment(begin=Z7, end=Z8)
    if self.W1 != self.W2:
        line_dict["8-9"] = Segment(begin=Z8, end=Z9)
    else:
        line_dict["8-9"] = None
    if self.H1 > 0:
        line_dict["9-10"] = Segment(begin=Z9, end=Z10)
    else:
        line_dict["9-10"] = None

    if self.W0 != self.W1:
        line_dict["10-11"] = Segment(begin=Z10, end=Z11)
    else:
        line_dict["10-11"] = None

    if self.H0 > 0:
        line_dict["11-12"] = Segment(begin=Z11, end=Z12)
    else:
        line_dict["11-12"] = None

    # Closing Arc (Rbo)
    line_dict["12-1"] = Arc1(begin=Z12, end=Z1, radius=-self.get_Rbo(lam=lam), is_trigo_direction=False)

    # Closing Active part
    line_dict["4-9"] = Segment(begin=Z4, end=Z9)
    line_dict["9-4"] = Segment(begin=Z9, end=Z4)

    line_dict["11-2"] = Segment(begin=Z11, end=Z2)
    line_dict["2-11"] = Segment(begin=Z2, end=Z11)

    return line_dict
