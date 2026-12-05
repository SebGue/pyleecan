"""Axes of the loss computation from the magnetic axes (stator and rotor frames)."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan.scidatatool.data_1d import Data1D

if TYPE_CHECKING:
    from pyleecan.scidatatool.data import Data


def comp_loss_axes(axes_dict_mag: dict[str, Data]) -> tuple[dict[str, Data], bool]:
    """Time and frequency axes of the losses, from the axes of the magnetic model.

    The mesh solution may be computed on two time axes, in the stator frame (``time_S``) and in the rotor frame
    (``time_R``, without anti-periodicity), whose periods differ: the losses are computed on the longer period, the
    values of the other frame mirrored to it. The frequency axis holds the average value only (0 Hz): the loss models
    in the frequency domain give the mean losses.

    Parameters
    ----------
    axes_dict_mag : dict
        Axes of the magnetic model (``Magnetics.comp_axes``, ``OutMag.axes_dict``)

    Returns
    -------
    axes_dict : dict
        Time axis of the losses ("time", without anti-periodicity) and frequency axis ("freqs": 0 Hz)
    is_mirror : bool
        True when the values of one frame are mirrored to the time axis of the losses
    """
    if "time_S" in axes_dict_mag and "time_R" in axes_dict_mag:
        Time_S = axes_dict_mag["time_S"].model_copy(deep=True)
        Time_R = axes_dict_mag["time_R"].model_copy(deep=True)
        if "antiperiod" in Time_S.symmetries:
            # No anti-periodicity of the losses: a constant value
            Time_S.symmetries = {"period": Time_S.symmetries["antiperiod"]}
        if "antiperiod" in Time_R.symmetries:
            raise ValueError(
                "The time axis of the rotor frame has no anti-periodicity (time_R)"
            )
        period_S = Time_S.get_values(is_oneperiod=True)[-1]
        period_R = Time_R.get_values(is_oneperiod=True)[-1]
        if period_S == period_R:
            Time, is_mirror = Time_S, False
        else:
            # The longer period of the two frames, the values of the other one mirrored
            Time_long = Time_S if period_S > period_R else Time_R
            per_t = int(Time_long.symmetries.get("period", 1))
            Time, is_mirror = (
                Time_long.get_axis_periodic(Nper=per_t, is_aper=False),
                True,
            )
    else:
        # Same time axis in both frames
        Time, is_mirror = axes_dict_mag["time"].model_copy(deep=True), False

    Freqs = Data1D(
        name="freqs",
        unit="Hz",
        values=np.array([0.0]),
        normalizations=dict(Time.normalizations or {}),
    )
    return {"time": Time, "freqs": Freqs}, is_mirror
