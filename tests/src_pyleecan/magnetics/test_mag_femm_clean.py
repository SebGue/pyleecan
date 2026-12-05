
import pytest

from pyleecan import load_machine
from pyleecan.magnetics.mag_femm import MagFEMM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1


@pytest.mark.femm
def test_FEMM_clean():
    """Test clean of MagFEMM."""

    Toyota_Prius = load_machine("Toyota_Prius")

    simu = Simu1(name="test_FEMM_clean", machine=Toyota_Prius)

    # Definition of a sinusoidal current
    simu.input = InputCurrent()
    simu.input.OP = OPdq(Id_ref=-100, Iq_ref=200, N0=2000)
    simu.input.Nt_tot = 4  # Number of time step
    simu.input.Na_tot = 256  # Spatial discretization

    # Definition of the magnetic simulation
    simu.mag = MagFEMM(
        type_BH_stator=2,
        type_BH_rotor=2,
        is_periodicity_a=True,
        is_periodicity_t=True,
        is_get_meshsolution=True,
    )

    out = simu.run()
    assert out.mag.meshsolution is not None and out.mag.B is not None

    # Clean out.mag and out.mag.internal
    out.mag.clean(3)
    # Level 3: the mesh solution, the air gap flux density and the torque removed
    assert out.mag.meshsolution is None and out.mag.B is None and out.mag.Tem is None
    assert out.mag.Tem_av is not None  # Kept


if __name__ == "__main__":
    test_FEMM_clean()
