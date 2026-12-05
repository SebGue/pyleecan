import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1


@pytest.mark.femm
def test_FEMM_slotless():
    """Test to compute the Flux in FEMM without slots and without sliding band.

    Electrical machine is an academic slotless machine inspired
    from [R. Pile et al., Application Limits of the Airgap Maxwell
    Tensor, CEFC, 2018] but with interior magnet such as Toyota
    Prius machine.
    """

    Slotless_CEFC = load_machine("Slotless_CEFC")
    simu = Simu1(name="test_FEMM_slotless", machine=Slotless_CEFC)

    simu.input = InputCurrent(
        OP=OPdq(N0=1200, Id_ref=0, Iq_ref=0),
        Ir=None,
        Na_tot=2**6,
        Nt_tot=1,
    )

    simu.mag = MagFEMM(
        type_BH_stator=0,
        type_BH_rotor=0,
        is_get_meshsolution=True,
        is_periodicity_a=False,
        is_periodicity_t=False,
        is_sliding_band=False,
    )

    out = simu.run()
    # Value of a run with FEMM 5.0 (non-regression; FEMM 4.2: other mesh)
    assert np.sqrt(np.mean(out.mag.B.components["radial"].values ** 2)) == pytest.approx(0.654, rel=0.02)

    return out


# To run it without pytest
if __name__ == "__main__":
    out = test_FEMM_slotless()
