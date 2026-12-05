"""ElecLUTdq: the outputs of Electrical, the parameters of the equivalent circuit interpolated in the look-up table
(computed apart by UseCaseLUTdq).
"""

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan._core.errors import FieldMissingError
from pyleecan.electrical import EEC_PMSM, EEC_SCIM, ElecLUTdq, Electrical
from pyleecan.output import LUTdq
from pyleecan.simulation import InputCurrent, OPdq, Simu1

LD, LQ, PHIM = 1e-3, 2e-3, 0.1
"""Inductances [H] and magnet flux linkage [Wb] of the linear machine"""


def linear_grid():
    """Grid of a linear machine."""
    Id, Iq = np.array([-100.0, 0.0]), np.array([0.0, 200.0])
    return LUTdq(
        Id=Id,
        Iq=Iq,
        phidm=PHIM,
        phid=PHIM + LD * Id[:, None] + 0 * Iq,
        phiq=0 * Id[:, None] + LQ * Iq,
        Lds=np.full((2, 2), LD),
        Lqs=np.full((2, 2), LQ),
        Ldi=np.full((2, 2), LD),
        Lqi=np.full((2, 2), LQ),
    )


def run(elec):
    """Output of an electrical model at Id = -50 A, Iq = 100 A."""
    simu = Simu1(name="elec_lut", machine=load_machine("Toyota_Prius"))
    simu.input = InputCurrent(
        OP=OPdq(N0=1000, Id_ref=-50, Iq_ref=100), Nt_tot=8, Na_tot=64
    )
    simu.elec = elec
    return simu.run()


def test_same_outputs_as_electrical():
    """The outputs of Electrical given the parameters interpolated in the table."""
    out = run(ElecLUTdq(eec=EEC_PMSM(type_skin_effect=0), LUT_enforced=linear_grid()))
    eec = out.elec.eec
    assert eec.Phid == pytest.approx(PHIM - 50 * LD)
    assert eec.Phiq == pytest.approx(100 * LQ)
    given = EEC_PMSM(
        R1=eec.R1,
        Ld=LD,
        Lq=LQ,
        Phid_mag=PHIM,
        Phiq_mag=0,
        type_skin_effect=0,
    )
    out_ref = run(Electrical(eec=given))
    assert out.elec.Tem_av == pytest.approx(out_ref.elec.Tem_av)
    assert out.elec.Pem_av == pytest.approx(out_ref.elec.Pem_av)
    for name in ("Ud", "Uq"):
        assert out.elec.OP.get_Ud_Uq()[name] == pytest.approx(
            out_ref.elec.OP.get_Ud_Uq()[name]
        )


def test_LUT_required():
    """No table: the model says how to compute it."""
    with pytest.raises(FieldMissingError, match="UseCaseLUTdq"):
        run(ElecLUTdq())


def test_eec_class():
    with pytest.raises(ValueError, match="EEC_PMSM, not EEC_SCIM"):
        run(ElecLUTdq(eec=EEC_SCIM(), LUT_enforced=linear_grid()))
