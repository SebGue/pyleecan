"""EEC_PMSM.update_from_ref: the parameters of the equivalent circuit interpolated in a LUTdq reduced to its grid
(ElecLUTdq; a linear machine: exact values), the resistance given or computed.
"""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.electrical import EEC_PMSM, ElecLUTdq
from pyleecan.output import LUTdq
from pyleecan.simulation import InputCurrent, OPdq, Simu1

LD, LQ, PHIM = 1e-3, 2e-3, 0.1
"""Inductances [H] and magnet flux linkage [Wb] of the linear machine"""


def linear_grid():
    """Grid of a linear machine, with a saturation along q (incremental and secant inductances differ)."""
    Id, Iq = np.array([-100.0, 0.0]), np.array([0.0, 100.0, 200.0])
    phiq = LQ * Iq - 2e-6 * Iq**2
    return LUTdq(
        Id=Id,
        Iq=Iq,
        phidm=PHIM,
        phid=PHIM + LD * Id[:, None] + 0 * Iq,
        phiq=0 * Id[:, None] + phiq,
        Lds=np.full((2, 3), LD),
        Lqs=0 * Id[:, None] + np.array([LQ, LQ - 2e-4, LQ - 4e-4]),
        Ldi=np.full((2, 3), LD),
        Lqi=0 * Id[:, None] + np.gradient(phiq, Iq),
    )


def run(eec):
    """Equivalent circuit of the output of ElecLUTdq at Id = -50 A, Iq = 150 A."""
    simu = Simu1(name="grid", machine=load_machine("Toyota_Prius"))
    simu.input = InputCurrent(
        OP=OPdq(N0=1000, Id_ref=-50, Iq_ref=150), Nt_tot=4, Na_tot=64
    )
    simu.elec = ElecLUTdq(eec=eec, LUT_enforced=linear_grid())
    simu.mag = None
    return simu.run().elec.eec


@pytest.mark.parametrize("type_skin_effect", [0, 1])
def test_update_from_ref(type_skin_effect):
    """Flux linkages and inductances of the operating point, interpolated; resistance of the winding."""
    eec = run(EEC_PMSM(type_skin_effect=type_skin_effect))
    assert eec.Phid_mag == PHIM and eec.Phiq_mag == 0
    assert eec.Phid == pytest.approx(PHIM - 50 * LD)
    assert eec.Phiq == pytest.approx(LQ * 150 - 2e-6 * (100**2 + 200**2) / 2)
    assert eec.Ld == pytest.approx(LD) and eec.Ld_inc == pytest.approx(LD)
    assert eec.Lq == pytest.approx(LQ - 3e-4)
    # Gradient on the grid: LQ - 4e-4 at Iq = 100 (centered), LQ - 6e-4 at Iq = 200 (one-sided)
    assert eec.Lq_inc == pytest.approx(LQ - 5e-4)
    assert eec.R1 > 0


def test_resistance():
    """The resistance is not in the table: the one given, else the one of the winding."""
    machine = load_machine("Toyota_Prius")
    expected = EEC_PMSM(Tsta=20, type_skin_effect=0)
    expected.comp_R1(machine=machine)
    assert run(EEC_PMSM(type_skin_effect=0)).R1 == pytest.approx(expected.R1)
    assert run(EEC_PMSM(R1=0.5, type_skin_effect=0)).R1 == 0.5
