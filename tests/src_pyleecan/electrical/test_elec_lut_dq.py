"""ElecLUTdq: the look-up table is given (computed apart by UseCaseLUTdq), the search grid follows its currents"""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical.elec_lut_dq import ElecLUTdq, _search_grid
from pyleecan.output import LUTdq
from pyleecan.simulation import InputCurrent, OPdq, Simu1


def test_LUT_required():
    """No table: the model says how to compute it"""
    simu = Simu1(machine=load_machine("Toyota_Prius"))
    simu.input = InputCurrent(OP=OPdq(N0=1000, Tem_av_ref=50), Nt_tot=8, Na_tot=64)
    simu.elec = ElecLUTdq(Urms_max=400, Irms_max=200)
    with pytest.raises(FieldMissingError, match="UseCaseLUTdq"):
        simu.run()


def test_search_grid():
    """Bounds of the currents of the table, n_interp shared in proportion to its currents"""
    LUT = LUTdq(Id=np.linspace(-200, 0, 5), Iq=np.linspace(0, 300, 15))
    assert _search_grid(LUT, 100) == (-200, 0, 0, 300, 25, 75)
    # A single current along an axis: kept
    LUT = LUTdq(Id=np.zeros(1), Iq=np.linspace(0, 300, 15))
    assert _search_grid(LUT, 100)[4:] == (1, 93)
