"""Axes of the losses from the magnetic axes (stator and rotor frames)."""

import numpy as np
import pytest

from pyleecan.loss.utils.axes import comp_loss_axes
from pyleecan.scidatatool.data_linspace import DataLinspace


def time(number, final, **symmetries):
    """Time axis: number steps on one period [0, final[, repeated by its symmetries."""
    return DataLinspace(
        name="time",
        unit="s",
        initial=0,
        final=final,
        number=number,
        include_endpoint=False,
        symmetries=symmetries,
    )


def test_same_frames():
    """One time axis: kept as it is, frequency axis of the mean values (0 Hz)."""
    axes, is_mirror = comp_loss_axes({"time": time(8, 0.01, period=2)})
    assert not is_mirror
    assert axes["time"].symmetries == {"period": 2}
    assert axes["time"].get_length(is_oneperiod=True) == 8
    np.testing.assert_array_equal(axes["freqs"].get_values(), [0.0])


def test_stator_antiperiod():
    """The anti-periodicity of the stator frame becomes a periodicity: the same period as the rotor frame."""
    axes, is_mirror = comp_loss_axes(
        {"time_S": time(8, 0.01, antiperiod=2), "time_R": time(8, 0.01, period=2)}
    )
    assert not is_mirror
    assert axes["time"].symmetries == {"period": 2}


def test_mirror():
    """Periods of the two frames different: the longer one, the values of the other frame mirrored."""
    # Same time steps: one period of the stator frame is two of the rotor frame
    axes, is_mirror = comp_loss_axes(
        {"time_S": time(8, 0.01, period=2), "time_R": time(4, 0.005, period=4)}
    )
    assert is_mirror
    # The period of the stator frame
    assert axes["time"].symmetries == {"period": 2}
    assert axes["time"].get_length(is_oneperiod=True) == 8
    assert axes["time"].get_values(is_oneperiod=True)[-1] == pytest.approx(0.01 * 7 / 8)


def test_rotor_antiperiod():
    with pytest.raises(ValueError, match="rotor frame"):
        comp_loss_axes(
            {"time_S": time(8, 0.01, period=2), "time_R": time(8, 0.01, antiperiod=2)}
        )
