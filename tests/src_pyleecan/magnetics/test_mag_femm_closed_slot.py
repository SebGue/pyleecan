import numpy as np
import pytest

from pyleecan import load_machine, load_material
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1


@pytest.mark.femm
def test_FEMM_closed_slot():
    """Test to compute the Flux in FEMM with closed slots and make sure that the simulation is running."""

    # Loading the Toyota Prius then closing its slots
    Toyota_Prius = load_machine("Toyota_Prius")
    M400 = load_material("M400-50A")
    Toyota_Prius.stator.slot.wedge_mat = M400
    simu = Simu1(name="test_FEMM_closed_slot", machine=Toyota_Prius)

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
        is_periodicity_a=True,
        is_periodicity_t=False,
    )

    out = simu.run()
    # Value of a run with FEMM 5.0 (non-regression; FEMM 4.2: other mesh)
    assert np.sqrt(np.mean(out.mag.B.components["radial"].values ** 2)) == pytest.approx(0.660, rel=0.02)

    return out


# To run it without pytest
if __name__ == "__main__":
    out = test_FEMM_closed_slot()
