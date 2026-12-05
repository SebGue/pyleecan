"""OutElec: theoretical frequencies of a continuous PWM."""

import numpy as np
import pytest

from pyleecan._core.errors import FieldMissingError
from pyleecan.import_data.import_gen_pwm import ImportGenPWM
from pyleecan.output.out_elec import OutElec
from pyleecan.simulation.op_dq import OPdq


def test_PWM_theoretical_frequencies():
    """Fundamental, and the sidebands of the multiples of the switching frequency."""
    elec = OutElec(OP=OPdq(felec=50), PWM=ImportGenPWM(fswi=5000))
    freqs, orders = elec.comp_PWM_theoretical_frequencies(freq_max=12000)
    assert freqs[0] == 50
    assert np.all(np.diff(freqs) > 0)
    assert (
        freqs.max() == 10350
    )  # The sidebands of 2 * fswi below freq_max (the last multiple was left out)
    # Odd multiple of fswi: even multiples of felec, not fswi itself
    assert {4900, 5100, 4800, 5200, 4700, 5300} <= set(freqs.tolist())
    assert 5000 not in freqs
    # Even multiple of fswi: odd multiples of felec, not the multiples of 3
    assert {9950, 10050, 9750, 10250} <= set(freqs.tolist())
    assert 10150 not in freqs
    assert (1, -2) in orders and (2, 1) in orders


def test_PWM_theoretical_frequencies_without_PWM():
    with pytest.raises(FieldMissingError, match="generate the input first"):
        OutElec(OP=OPdq(felec=50)).comp_PWM_theoretical_frequencies()
