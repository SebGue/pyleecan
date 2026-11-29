import numpy as np
from ....Classes_pydantic.geometry.segment import Segment
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination


def comp_magnetization_dict(self, is_north=True, lam: Lamination | None = None) -> dict:
    """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
    Mangetization angle with Hole centered on Ox axis

    Parameters
    ----------
    self : HoleM51
        a HoleM51 object
    is_north: True
        True: comp north magnetization, else add pi [rad]
    lam : Lamination, optional
        Lamination holding the hole (default: the parent)

    Returns
    -------
    mag_dict: dict
        magnetization dictionary (key=magnet_X, value=angle[rad])
    """

    # Comp magnet
    point_dict = self._comp_point_coordinate(lam=lam)

    mag_dict = dict()
    S0 = Segment(begin=point_dict["Z18"], end=point_dict["Z19"])
    mag_dict["magnet_0"] = S0.comp_normal()
    S1 = Segment(begin=point_dict["Z13"], end=point_dict["Z14"])
    mag_dict["magnet_1"] = S1.comp_normal()
    S2 = Segment(begin=point_dict["Z8"], end=point_dict["Z9"])
    mag_dict["magnet_2"] = S2.comp_normal()

    if not is_north:
        mag_dict["magnet_0"] += np.pi
        mag_dict["magnet_1"] += np.pi
        mag_dict["magnet_2"] += np.pi

    if self.magnetization_dict_offset is not None:
        for key, value in self.magnetization_dict_offset:
            mag_dict[key] += value

    return mag_dict
