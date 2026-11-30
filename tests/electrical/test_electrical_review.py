"""Step 6 review of electrical: equivalent circuits without FEMM."""

from os.path import join

import numpy as np
import pytest

from pyleecan._core.io.load import load
from pyleecan.definitions import DATA_DIR
from pyleecan.electrical.drive_wave import DriveWave
from pyleecan.electrical.eec_lsrpm import EEC_LSRPM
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
    """The current given by the voltage gives this voltage back"""
    eec = eec_pmsm(Ud_ref=-10, Uq_ref=40)
    out = eec.solve()
    eec2 = eec_pmsm(Id_ref=out["Id"], Iq_ref=out["Iq"])
    eec2.Phid = eec2.Ld * out["Id"] + eec2.Phid_mag
    eec2.Phiq = eec2.Lq * out["Iq"]
    out2 = eec2.solve()
    assert out2["Ud"] == pytest.approx(-10) and out2["Uq"] == pytest.approx(40)
    eec.Lq = None
    with pytest.raises(ValueError, match="You must set Lq"):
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
    """The current given by the voltage gives this voltage back"""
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
    return load(join(DATA_DIR, "machine", "Railway_Traction.json"))


def test_scim_needs_its_tables():
    eec = eec_scim(U0_ref=200, slip_ref=0.03)
    eec.Lm_table = None
    with pytest.raises(ValueError, match="You must set Lm_table"):
        eec.solve()


def test_lsrpm():
    with pytest.raises(NotImplementedError):
        EEC_LSRPM().solve(None)


def test_drive_wave():
    """OutElec.time does not exist"""
    drive = DriveWave(wave=ImportMatrixVal(value=np.ones((3, 4))), is_current=True)
    assert drive.get_wave().axes[1].get_length() == 4
    output = Output(simu=Simu1())
    times = np.array([0.0, 0.1, 0.2, 0.3])
    output.elec.axes_dict = {"time": Data1D(name="time", unit="s", values=times)}
    wave = drive.get_wave(output=output)
    assert wave.symbol == "I" and wave.axes[1].get_values().tolist() == times.tolist()
