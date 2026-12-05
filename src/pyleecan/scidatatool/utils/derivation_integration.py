"""Derivation and integration along an axis."""

import numpy as np

from pyleecan._core.lazy_modules import scipy_integrate
from pyleecan._core.errors import AxisError


def antiderivate(
    values: np.ndarray,
    ax_val: np.ndarray,
    index: int,
    Nper: int,
    is_aper: bool,
    is_phys: bool,
    is_freqs: bool,
) -> np.ndarray:
    """Returns the anti-derivate of values along given axis
    values is assumed to be periodic and axis is assumed to be a linspace.

    Parameters
    ----------
    values: ndarray
        array to derivate
    ax_val: ndarray
        axis values
    index: int
        index of axis along which to derivate
    Nper: int
        number of periods to replicate
    is_aper: bool
        True if values is anti-periodic along axis
    is_phys: bool
        True if physical quantity (time/angle/z)
    is_freqs: bool
        True if frequency axis

    Returns
    -------
    values: ndarray
        anti-derivate of values
    """

    if is_freqs:
        dim_array = np.ones((1, values.ndim), int).ravel()
        dim_array[index] = -1
        axis_reshaped = ax_val.reshape(dim_array)
        values = values / (axis_reshaped * 2 * 1j * np.pi)

    elif is_phys:
        if ax_val.size > 1:
            # Swap axis to always have integration axis on 1st position
            values = np.swapaxes(values, index, 0)
            if Nper is None:
                # Taking input values
                values_full = values
                ax_full = ax_val
            else:
                # Add last point to axis
                ax_full = np.concatenate(
                    (
                        ax_val,
                        np.array([ax_val[-1] + ax_val[1] - ax_val[0]]),
                    )
                )
                # Get values on a full (anti-)period
                shape = list(values.shape)
                shape[0] = shape[0] + 1
                values_full = np.zeros(shape, dtype=values.dtype)
                values_full[:-1, ...] = values
                # Add first sample at the end of values to integrate on last interval
                # Last value is the same as (respectively the opposite of) the first value
                # in case of periodicity (respectively anti-periodicity)
                values_full[-1, ...] = (-1) ** int(is_aper) * values[0, ...]
            if is_aper and Nper is not None:
                # Anti-periodic (half period stored): the integral from the first point, and the
                # constant making the antiderivative anti-periodic too, F(T/2) = -F(0)
                integral = scipy_integrate.cumulative_trapezoid(
                    values_full, x=ax_full, axis=0, initial=0
                )
                values = integral[:-1, ...] - integral[-1, ...] / 2
            else:
                # Anti-derivate along axis (periodic: the integral over the whole period, zero
                # for a signal without mean value, is the first one)
                values = np.roll(
                    scipy_integrate.cumulative_trapezoid(
                        values_full, x=ax_full, axis=0
                    ),
                    shift=1,
                    axis=0,
                )
                # Integration constant is given by removing average value
                values = values - np.mean(values, axis=0)
            # Get N first values and swap axes back to origin
            values = np.swapaxes(values, 0, index)

        else:
            raise Exception("Cannot anti-derivate along axis if axis size is 1")

    else:
        raise AxisError("Derivation only available for time/angle/z/freqs")

    return values


def integrate_local(
    values: np.ndarray,
    ax_val: np.ndarray,
    index: int,
    Nper: int,
    is_aper: bool,
    is_phys: bool,
    is_freqs: bool,
) -> np.ndarray:
    """Returns the local integral of values along given axis (does not change the axis).

    Parameters
    ----------
    values: ndarray
        array to derivate
    ax_val: ndarray
        axis values
    index: int
        index of axis along which to derivate
    Nper: int
        number of periods to replicate
    is_aper: bool
        True if values is anti-periodic along axis
    is_phys: bool
        True if physical quantity (time/angle/z)
    is_freqs: bool
        True if frequency axis

    Returns
    -------
    values_integ: ndarray
        local integration of values
    """

    if not is_phys:
        raise AxisError("Integration only available for time/angle/z")

    if ax_val.size > 1:
        values = np.swapaxes(values, index, 0)
        values_integ = np.zeros(values.shape, dtype=np.result_type(values, float))

        # Distribute the integral of each segment (trapezoid) on the two points
        for ii in range(ax_val.size - 1):
            val = (values[ii] + values[ii + 1]) / 2 * (ax_val[ii + 1] - ax_val[ii])
            values_integ[ii] += val / 2
            values_integ[ii + 1] += val / 2

        values_integ = np.swapaxes(values_integ, index, 0)

    else:
        raise Exception("Cannot anti-derivate along axis if axis size is 1")

    return values_integ


def integrate_local_pattern(
    values: np.ndarray, ax_val: np.ndarray, index: int
) -> tuple[np.ndarray, np.ndarray]:
    """Returns the local integral of values along given axis (does not change the axis).

    Parameters
    ----------
    values: ndarray
        array to derivate
    ax_val: ndarray
        axis values
    index: int
        index of axis along which to derivate

    Returns
    -------
    values_integ: ndarray
        local integration of values
    """

    if ax_val.size > 1:
        # Swap axis to always have integration axis on 1st position
        values = np.swapaxes(values, index, 0)

        # Init output arrays
        shape = list(values.shape[1:])
        shape.insert(0, values.shape[0] - 1)
        values_int = np.zeros(shape, dtype=values.dtype)
        ax_int = np.zeros(shape[0])

        # Trapezoidal integration on each segment and calculate position of each segment middle
        for ii in range(shape[0]):
            values_int[ii, ...] = scipy_integrate.trapezoid(
                values[ii : ii + 2, ...], x=ax_val[ii : ii + 2], axis=0
            )
            ax_int[ii] = np.mean(ax_val[ii : ii + 2])

        # Remove zero length interval
        Ia = np.nonzero(np.diff(ax_val))[0]
        values_int = values_int[Ia, ...]
        ax_int = ax_int[Ia]

        values_int = np.swapaxes(values_int, index, 0)

    else:
        raise Exception("Cannot locally integrate along axis if axis size is 1")

    return values_int, ax_int


def integrate(
    values: np.ndarray,
    ax_val: np.ndarray,
    index: int,
    Nper: int,
    is_aper: bool,
    is_phys: bool,
    is_mean: bool = False,
) -> np.ndarray:
    """Returns the integral of values along given axis.

    Parameters
    ----------
    values: ndarray
        array to integrate
    ax_val: ndarray
        axis values
    index: int
        index of axis along which to derivate
    Nper: int
        number of periodicities along axis
    is_aper: bool
        True if values is anti-periodic along axis
    is_phys: bool
        True if physical quantity (time/angle/z)
    is_mean: bool
        True to divide integrated value by integration interval (mean value)

    Returns
    -------
    values: ndarray
        integration of values
    """

    if not is_phys:
        raise AxisError("Integration only available for time/angle/z")

    if ax_val.size > 1:
        shape = list(values.shape)
        if is_aper:
            # Integration of anti-periodic signal yields zero
            shape0 = [s for ii, s in enumerate(shape) if ii != index]
            values = np.zeros(shape0, dtype=values.dtype)
        else:
            # Swap axis to always have integration axis on 1st position
            values = np.swapaxes(values, index, 0)
            if Nper is None:
                # Taking input values
                values_full = values
                ax_full = ax_val
                Nper = 1
            else:
                # Add last point to axis in case of periodicity
                ax_full = np.concatenate(
                    (
                        ax_val,
                        np.array([ax_val[-1] + ax_val[1] - ax_val[0]]),
                    )
                )
                # Rebuild values on a full (anti-)period
                shape[index], shape[0] = shape[0], shape[index]
                shape[0] = shape[0] + 1
                values_full = np.zeros(shape, dtype=values.dtype)
                values_full[:-1, ...] = values
                # Add first sample at the end of values to integrate on last interval
                # Last value is the same as (respectively the opposite of) the first value
                # in case of periodicity (respectively anti-periodicity)
                values_full[-1, ...] = values[0, ...]
            # Integrate along axis
            try:
                values = Nper * getattr(np, "trapz")(values_full, x=ax_full, axis=0)
            except AttributeError:
                # trapz was deprecated in numpy 2.0
                values = Nper * np.trapezoid(values_full, x=ax_full, axis=0)
            except Exception as e:
                raise e
            # Readd first dim and swap axes back to origin
            values = np.swapaxes(values[None, ...], 0, index)

            if is_mean:
                # Taking mean value by dividing by integration interval
                interval = Nper * (np.nanmax(ax_full) - np.nanmin(ax_full))
                values /= interval

    else:
        raise Exception("Cannot anti-derivate along axis if axis size is 1")

    return values


def derivate(
    values: np.ndarray,
    ax_val: np.ndarray,
    index: int,
    Nper: int,
    is_aper: bool,
    is_phys: bool,
    is_freqs: bool,
) -> np.ndarray:
    """Returns the first derivate of values along given axis
    values is assumed to be periodic and axis is assumed to be a linspace.

    Parameters
    ----------
    values: ndarray
        array to derivate
    ax_val: ndarray
        axis values
    index: int
        index of axis along which to derivate
    Nper: int
        number of periods to replicate
    is_aper: bool
        True if values is anti-periodic along axis
    is_phys: bool
        True if physical quantity (time/angle/z)
    is_freqs: bool
        True if frequency axis

    Returns
    -------
    values: ndarray
        derivate of values
    """

    if is_freqs:
        dim_array = np.ones((1, values.ndim), int).ravel()
        dim_array[index] = -1
        axis_reshaped = ax_val.reshape(dim_array)
        values = values * axis_reshaped * 2 * 1j * np.pi

    elif is_phys:
        if ax_val.size > 1:
            # Swap axis to always have integration axis on 1st position
            values = np.swapaxes(values, index, 0)
            if Nper is None or is_aper is None:
                # Taking input values
                values_full = values
                ax_full = ax_val
            else:
                # Create the full vector of axis values
                ax_full = np.concatenate(
                    (
                        np.array([ax_val[0] - ax_val[1]]),
                        ax_val,
                        np.array([ax_val[-1] + ax_val[1] - ax_val[0]]),
                    )
                )
                # Rebuild values on a full (anti-)period
                shape = list(values.shape)
                shape[0] = shape[0] + 2
                values_full = np.zeros(shape, dtype=values.dtype)
                values_full[1:-1, ...] = values
                # Add first and last samples at the end and start of values to make values_full periodic
                # Last value is the same as (respectively the opposite of) the first value
                # in case of periodicity (respectively anti-periodicity)
                values_full[-1, ...] = (-1) ** int(is_aper) * values[0, ...]
                values_full[0, ...] = (-1) ** int(is_aper) * values[-1, ...]
            # Derivate along axis
            values = np.gradient(values_full, ax_full, axis=0)
            # Get N first values and swap axes back to origin
            values = np.swapaxes(values[1:-1, ...], 0, index)

        else:
            raise Exception("Cannot derivate along axis if axis size is 1")
    else:
        raise AxisError("Derivation only available for time/angle/z/freqs")

    return values
