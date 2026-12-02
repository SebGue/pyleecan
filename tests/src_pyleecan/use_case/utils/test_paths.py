"""Values read and set by their path in an object"""

import numpy as np
import pytest

from pyleecan.simulation import InputCurrent, OPdq, Simu1
from pyleecan.use_case.utils.paths import get_path, set_path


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


def test_set_path():
    simu = Simu1(input=InputCurrent(Nt_tot=8))
    set_path(simu, "input.Nt_tot", 4)
    assert simu.input.Nt_tot == 4
    data = {"values": [0, 0]}
    set_path(data, "values.1", 3)
    set_path(data, "new", 1)
    assert data == {"values": [0, 3], "new": 1}
    with pytest.raises(AttributeError, match="has no field Nt"):
        set_path(simu, "input.Nt", 4)  # A misspelt field
    with pytest.raises(AttributeError, match="mag is None"):
        set_path(simu, "mag.Kmesh_fineness", 1)
