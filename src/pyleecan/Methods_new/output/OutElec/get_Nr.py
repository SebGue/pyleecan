import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data import Data


def get_Nr(self, Time: Data | None = None) -> np.ndarray:
    """Create speed in function of time vector Nr

    Parameters
    ----------
    self : OutElec
        An OutElec object
    Time : Data
        a time axis (SciDataTool Data object)

    Returns
    -------
    Nr: ndarray
        speed in function of time
    """

    if Time is None:
        if self.axes_dict is not None and "time" in self.axes_dict:
            Time = self.axes_dict["time"]
        else:
            raise Exception('You must define "time" property before calling get_Nr')

    if self.OP.get_N0() is None:
        raise Exception('You must define "N0" before calling get_Nr')

    # Same speed for every timestep
    Nr = self.OP.get_N0() * np.ones(Time.get_length(is_smallestperiod=True))

    return Nr
