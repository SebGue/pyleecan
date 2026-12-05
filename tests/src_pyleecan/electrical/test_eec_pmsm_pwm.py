"""EEC_PMSM.solve_PWM: currents of a PWM voltage, solved in the dqh frame for each voltage harmonic.

With Ld = Lq the circuit is the same in each phase: the current of a harmonic is its voltage divided by the
impedance R1 + j * 2 * pi * f * L of the phase, whatever its sequence and the direction of the currents.
"""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.electrical.eec_pmsm import EEC_PMSM
from pyleecan.electrical.electrical import Electrical
from pyleecan.import_data.import_gen_pwm import ImportGenPWM
from pyleecan.simulation.input_current import InputCurrent
from pyleecan.simulation.input_voltage import InputVoltage
from pyleecan.simulation.op_dq import OPdq
from pyleecan.simulation.simu1 import Simu1

L = 1e-3
"""Inductance of the phases [H]"""
R1 = 0.05
"""Resistance of the phases [Ohm]"""
U0 = 0.8 * 500 / (2 * np.sqrt(2))
"""RMS fundamental voltage (modulation index 0.8 on a 500 V bus) [V]"""


def run(current_dir=-1, L_inc=None, input_class=InputVoltage):
    """Electrical simulation with a sine PWM, without skin effect."""
    simu = Simu1(name="eec_pwm", machine=load_machine("Toyota_Prius"))
    if input_class is InputVoltage:
        OP = OPdq(N0=1000, Ud_ref=U0, Uq_ref=0)
        PWM = ImportGenPWM(fmax=40000, fswi=5000, Vdc1=500, typePWM=8, U0=U0)
    else:
        OP = OPdq(N0=1000, Id_ref=-50, Iq_ref=200)
        PWM = ImportGenPWM(fmax=40000, fswi=5000, Vdc1=500, typePWM=8)
    simu.input = input_class(
        OP=OP, Na_tot=64, Nt_tot=256, current_dir=current_dir, PWM=PWM
    )
    eec = EEC_PMSM(
        R1=R1,
        Ld=L,
        Lq=L,
        Ld_inc=L_inc,
        Lq_inc=L_inc,
        Phid_mag=0.1,
        Phiq_mag=0,
        type_skin_effect=0,
    )
    simu.elec = Electrical(eec=eec, freq_max=20000, type_skin_effect=0)
    return simu, simu.run()


def harmonics(out):
    """Frequencies above 1 kHz, magnitudes of the voltage and of the current of the first phase."""
    Us, Is = out.elec.Us, out.elec.Is
    U = Us.get_magnitude_along("freqs", "phase[0]")
    current = Is.get_magnitude_along("freqs", "phase[0]")
    np.testing.assert_allclose(current["freqs"], U["freqs"])
    is_harm = U["freqs"] > 1000
    return U["freqs"][is_harm], U[Us.symbol][is_harm], current[Is.symbol][is_harm]


@pytest.mark.parametrize("current_dir", [-1, 1])
def test_harmonics_per_phase(current_dir):
    """Each harmonic current is the one of the phase circuit (the direction of the currents was not taken into
    account: each harmonic got the impedance of the one 2 * felec away).
    """
    _, out = run(current_dir=current_dir)
    freqs, U, current = harmonics(out)
    assert freqs.size > 10  # Sidebands of 1, 2 and 3 times the switching frequency
    np.testing.assert_allclose(
        current, U / np.abs(R1 + 2j * np.pi * freqs * L), rtol=1e-6
    )


def test_fundamental():
    """The fundamental current is the one of the circuit at the fundamental voltage of the PWM."""
    _, out = run()
    OP = out.elec.OP
    eec = EEC_PMSM(R1=R1, Ld=L, Lq=L, Phid_mag=0.1, Phiq_mag=0)
    eec.OP = OPdq(
        felec=OP.get_felec(), Ud_ref=OP.get_Ud_Uq()["Ud"], Uq_ref=OP.get_Ud_Uq()["Uq"]
    )
    expected = eec.solve()
    assert OP.get_Id_Iq()["Id"] == pytest.approx(expected["Id"])
    assert OP.get_Id_Iq()["Iq"] == pytest.approx(expected["Iq"])
    # Fundamental of the PWM close to the one asked
    assert OP.get_Ud_Uq()["Ud"] == pytest.approx(U0, rel=0.05)


def test_incremental_inductance():
    """The harmonics use the incremental inductances, the fundamental the secant ones: half the incremental
    inductances, about twice the harmonic currents (the coupling terms keep the secant inductances).
    """
    _, out = run()
    _, out_inc = run(L_inc=L / 2)
    freqs, U, current = harmonics(out_inc)
    np.testing.assert_allclose(
        current, U / np.abs(R1 + 2j * np.pi * freqs * L / 2), rtol=0.03
    )
    assert not np.allclose(current, harmonics(out)[2] * 2, rtol=1e-3)
    assert out_inc.elec.OP.get_Id_Iq()["Id"] == pytest.approx(
        out.elec.OP.get_Id_Iq()["Id"]
    )


def test_time_axis():
    """The current and the voltage are given on the time axis of the simulation."""
    _, out = run()
    time = out.elec.axes_dict["time"].get_values()
    assert time.size == 256
    for data in (out.elec.Us, out.elec.Is):
        np.testing.assert_allclose(data.get_axes("time")[0].get_values(), time)


def test_input_operating_point_kept():
    """Current driven: the electrical model stores the currents of the PWM in the operating point of the
    output, not in the one of the input.
    """
    simu, out = run(input_class=InputCurrent)
    assert out.elec.OP is not simu.input.OP
    assert simu.input.OP.Id_ref == -50
    assert simu.input.OP.Iq_ref == 200
    assert simu.input.OP.Ud_ref is None
