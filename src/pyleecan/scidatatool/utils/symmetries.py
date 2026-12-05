"""Symmetries of the axes: rebuilding and reduction of the values."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.errors import AxisError

if TYPE_CHECKING:
    pass


def rebuild_symmetries(values: np.ndarray, axis_index: int, symmetries: dict):
    """Reconstructs the field of a Data object taking symmetries into account.

    Parameters
    ----------
    values: ndarray
        ndarray of a field
    axis_index: int
        Index of the axis along which the symmetry is made
    symmetries: dict
        Dictionary of the symmetries along one axis

    Returns
    -------
    ndarray of the reconstructed field
    """
    if "period" in symmetries.keys():
        values = mytile(values, symmetries["period"], axis_index)
    elif "antiperiod" in symmetries.keys():
        values2 = np.concatenate((values, np.negative(values)), axis=axis_index)
        values3 = mytile(values2, symmetries["antiperiod"] // 2, axis_index)
        if symmetries["antiperiod"] % 2 == 1:
            values = np.concatenate((values3, values), axis=axis_index)
        else:
            values = values3
    return values


def rebuild_symmetries_axis(values: np.ndarray, symmetries: dict):
    """Reconstructs the field of a Data object taking symmetries into account.

    Parameters
    ----------
    values: ndarray
        ndarray of a the axis values
    symmetries: dict
        Dictionary of the symmetries along the axis

    Returns
    -------
    ndarray of the reconstructed axis
    """
    values_new = values
    if "period" in symmetries.keys():
        for _ in range(symmetries["period"] - 1):
            if len(values) == 1:
                if "delta" in symmetries.keys():
                    values_new = np.append(
                        values_new, values_new[-1] + symmetries["delta"]
                    )
                else:
                    raise AxisError("must provide delta for symmetries with one sample")
            else:
                values_new = np.concatenate(
                    (
                        values_new,
                        values + (values_new[-1] - values_new[-2]) + values_new[-1],
                    )
                )
    elif "antiperiod" in symmetries.keys():
        for _ in range(symmetries["antiperiod"] - 1):
            if len(values) == 1:
                if "delta" in symmetries.keys():
                    values_new = np.append(
                        values_new, values_new[-1] + symmetries["delta"]
                    )
                else:
                    raise AxisError("must provide delta for symmetries with one sample")
            else:
                values_new = np.concatenate(
                    (
                        values_new,
                        values + (values_new[-1] - values_new[-2]) + values_new[-1],
                    )
                )
    return values_new


def mytile(values, n, axis_index):
    """Repeat an array n times along an axis."""
    values_shape = values.shape
    reps = np.ones(len(values_shape), dtype=int)
    reps[axis_index] = n
    return np.tile(values, reps)
