"""Step 6 review of electrical: equivalent circuits without FEMM."""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical.drive_wave import DriveWave
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.eec_scim import EEC_SCIM
from pyleecan.import_data.import_matrix_val import ImportMatrixVal
from pyleecan.output.output import Output
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.op_slip import OPslip
from pyleecan.simulation.simu1 import Simu1


def eec_pmsm(**op):
    return EEC_PMSM(
        R1=0.1,
        Ld=1e-3,
        Lq=2e-3,
        Phid_mag=0.1,
        Phiq_mag=0.0,
        OP=OPdq(N0=1000, felec=50, **op),
    )


def test_pmsm_voltage_and_current():
    """The current given by the voltage gives this voltage back."""
    eec = eec_pmsm(Ud_ref=-10, Uq_ref=40)
    out = eec.solve()
    eec2 = eec_pmsm(Id_ref=out["Id"], Iq_ref=out["Iq"])
    eec2.Phid = eec2.Ld * out["Id"] + eec2.Phid_mag
    eec2.Phiq = eec2.Lq * out["Iq"]
    out2 = eec2.solve()
    assert out2["Ud"] == pytest.approx(-10) and out2["Uq"] == pytest.approx(40)
    eec.Lq = None
    with pytest.raises(ValueError, match="Ld and Lq are not computed"):
        eec.solve()


def eec_scim(**op):
    return EEC_SCIM(
        R1=0.5,
        R2=0.4,
        L1=1e-3,
        L2=2e-3,
        Rfe=1e12,
        K21I=1.0,
        Lm_table=np.array([0.05, 0.05]),
        Im_table=np.array([0.0, 100.0]),
        OP=OPslip(felec=50, **op),
    )


@pytest.mark.parametrize("slip", [0, 0.03])
def test_scim_voltage_and_current(slip):
    eec = eec_scim(U0_ref=200, slip_ref=slip)
    eec.Lm = 0.05
    if slip == 0:
        eec.R2 = None  # Not used at synchronous speed
    assert eec.solve_elementary() == pytest.approx(0)


def test_scim_solve():
    """The current given by the voltage gives this voltage back."""
    eec = eec_scim(U0_ref=200, slip_ref=0.03)
    out = eec.solve()
    current = complex(out["Id"], out["Iq"])
    assert abs(current) > 0 and abs(out["Ir"]) > 0
    eec2 = eec_scim(I0_ref=abs(current), IPhi0_ref=np.angle(current), slip_ref=0.03)
    out2 = eec2.solve()
    assert out2["Ud"] == pytest.approx(200) and out2["Uq"] == pytest.approx(0, abs=1e-6)
    eec2.comp_joule_losses(out2, machine=machine())
    assert out2["Pj_losses"] == pytest.approx(
        3 * (0.5 * abs(eec2.I1) ** 2 + 0.4 * abs(eec2.I2) ** 2)
    )


def machine():
    return load_machine("Railway_Traction")


def test_scim_needs_its_tables():
    eec = eec_scim(U0_ref=200, slip_ref=0.03)
    eec.Lm_table = None
    with pytest.raises(ValueError, match="Lm_table and Im_table are not computed"):
        eec.solve()


def test_drive_wave():
    """OutElec.time does not exist."""
    drive = DriveWave(wave=ImportMatrixVal(value=np.ones((3, 4))), is_current=True)
    assert drive.get_wave().axes[1].get_length() == 4
    output = Output(simu=Simu1())
    times = np.array([0.0, 0.1, 0.2, 0.3])
    output.elec.axes_dict = {"time": Data1D(name="time", unit="s", values=times)}
    wave = drive.get_wave(output=output)
    assert wave.symbol == "I" and wave.axes[1].get_values().tolist() == times.tolist()


def test_eec_without_operating_point():
    """The equivalent circuits say what is missing, OP or the parameters."""
    with pytest.raises(FieldMissingError, match="EEC_PMSM.OP is not set"):
        EEC_PMSM().solve()
    with pytest.raises(FieldMissingError, match="call comp_parameters first"):
        EEC_PMSM(OP=OPdq(N0=1000, felec=50, Id_ref=0, Iq_ref=10)).solve()
    with pytest.raises(FieldMissingError, match="EEC_SCIM.OP is not set"):
        EEC_SCIM().solve_elementary()


def test_comp_methods_return_their_values():
    """The comp_* methods of the circuits set their parameters and return them."""
    eec = eec_pmsm(Id_ref=-20, Iq_ref=40)
    eec.Ld, eec.Lq = None, None
    eec.Phid, eec.Phiq = 0.08, 0.06
    assert eec.comp_Ld(machine=machine()) == eec.Ld == pytest.approx(1e-3)
    assert eec.comp_Lq(machine=machine()) == eec.Lq == pytest.approx(1.5e-3)
    assert eec_pmsm(Id_ref=0, Iq_ref=40).comp_Ld(machine=machine()) is None

    scim = eec_scim(U0_ref=200, slip_ref=0.03)
    scim.K21Z = None
    R2 = scim.comp_R2(R2_ref=None, machine=machine())
    assert (scim.K21Z, scim.K21I) == scim.comp_K21(machine=machine())
    assert R2 == scim.R2 > 0
    assert scim.comp_R1(machine=machine()) == scim.R1 > 0
    assert scim.comp_L1(1e-3) == scim.L1 == pytest.approx(1e-3)
    assert scim.comp_L2(2e-3) == scim.L2 == pytest.approx(2e-3)
