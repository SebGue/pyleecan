import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1


@pytest.mark.femm
def test_FEMM_LamSlotMultiWind():
    """Test to compute the Flux in FEMM with LamSlotMultiWind."""

    SPMSM_LamSlotMultiWind = load_machine("SPMSM_LamSlotMultiWind")
    simu = Simu1(name="test_FEMM_LamSlotMultiWind", machine=SPMSM_LamSlotMultiWind)

    # SPMSM_LamSlotMultiWind.stator.sym_dict_enforced = {
    #     "per_a": 1,
    #     "is_antiper_a": True,
    #     "per_t": 1,
    #     "is_antiper_t": False,
    # }
    simu.input = InputCurrent(
        OP=OPdq(N0=1200, Id_ref=0, Iq_ref=0),
        Ir=None,
        Na_tot=2**6,
        Nt_tot=1,
    )

    simu.mag = MagFEMM(
        type_BH_stator=0,
        type_BH_rotor=0,
        is_periodicity_a=True,
        is_periodicity_t=False,
        is_fast_draw=False,
    )
    simu.elec = None
    simu.force = None

    out = simu.run()
    # Value of a run with FEMM 5.0 (non-regression; FEMM 4.2: other mesh)
    assert np.sqrt(np.mean(out.mag.B.components["radial"].values ** 2)) == pytest.approx(0.680, rel=0.02)
    # out.mag.Tem.plot_2D_Data("time")


# To run it without pytest
if __name__ == "__main__":
    out = test_FEMM_LamSlotMultiWind()
