"""Phase 2: the pydantic classes have no parent links.

The methods get their containers as arguments; these tests cover the call
chains that read them from the parents before (release_v2): the pydantic
objects keep no parent, a slot setter cannot reach its lamination, the frame
mass needs the machine, the equivalent circuit computes its resistance from
the machine of the simulation.
"""

from os.path import join

import pytest

from backend_classes.electrical.eec_pmsm import EEC_PMSM
from backend_classes.electrical.electrical import Electrical
from backend_classes.machine.frame_bar import FrameBar
from backend_classes.simulation.input_voltage import InputVoltage
from backend_classes.simulation.op_dq import OPdq
from backend_classes.simulation.simu_1 import Simu1
from backend_classes.slot.slot_w_11 import SlotW11
from backend_functions.load import load
from pyleecan.definitions import DATA_DIR


@pytest.fixture
def prius():
    return load(join(DATA_DIR, "Machine", "Toyota_Prius.json"))


def test_pydantic_objects_have_no_parent(prius, request):
    if request.config.getoption("--backend") != "pydantic":
        pytest.skip("Phase 2 change of the pydantic classes")
    assert not hasattr(prius.stator.slot, "parent")
    assert not hasattr(prius.rotor.hole[0], "parent")


def test_set_W3_without_lamination_clears_W1_W2(prius):
    """The constant tooth widths are recomputed by the next method given the
    lamination (the setter has none)."""
    lam = prius.stator
    lam.slot = SlotW11(
        Zs=48, W0=2e-3, H0=1e-3, H1=1e-3, H2=30e-3, R1=1e-3, W3=4e-3,
        is_cstt_tooth=True,
    )
    surface = lam.slot.comp_surface(lam=lam)
    assert lam.slot.W1 is not None and lam.slot.W2 is not None
    lam.slot.W3 = 3e-3
    assert lam.slot.W1 is None and lam.slot.W2 is None
    assert lam.slot.comp_surface(lam=lam) != surface  # Recomputed from W3
    assert lam.slot.W1 is not None


def test_frame_bar_mass_from_the_machine(prius):
    prius.frame = FrameBar(
        Nbar=9, wbar=0.01, Lfra=0.12, Rint=prius.stator.Rext + 0.01,
        Rext=prius.stator.Rext + 0.02, mat_type=prius.stator.mat_type,
    )
    masses = prius.comp_masses()
    assert masses["Frame"] > 0
    assert prius.frame.comp_mass(machine=prius) == masses["Frame"]


def test_eec_resistance_from_the_simulation_machine(prius):
    """R1 not given: computed from the machine passed by Electrical.run."""
    simu = Simu1(name="test_phase2_eec", machine=prius)
    simu.input = InputVoltage(OP=OPdq(N0=1000, Ud_ref=50, Uq_ref=100), Na_tot=64, Nt_tot=64)
    simu.elec = Electrical(eec=EEC_PMSM(Ld=0.0005, Lq=0.001, Phid_mag=0.1, Phiq_mag=0))
    out = simu.run()
    assert out.elec.eec.R1 is not None and out.elec.eec.R1 > 0
    assert out.elec.OP.get_felec() == 1000 * prius.get_pole_pair_number() / 60
