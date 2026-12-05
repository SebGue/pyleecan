"""Values read by their path in an object."""

import numpy as np
import pytest

from pyleecan.simulation import InputCurrent, OPdq, Simu1
from pyleecan.use_case.utils.paths import get_path


def test_get_path():
    simu = Simu1(input=InputCurrent(OP=OPdq(N0=1000), Nt_tot=8))
    data = {"simu": simu, "list": [1, 2], "array": np.eye(2)}
    assert get_path(data, "simu.input.OP.N0") == 1000
    assert get_path(data, "list.1") == 2
    assert get_path(data, "array.1.1") == 1
    with pytest.raises(AttributeError, match="has no attribute Nt"):
        get_path(simu, "input.Nt")
    with pytest.raises(AttributeError, match="None before"):
        get_path(simu, "mag.Kmesh_fineness")
