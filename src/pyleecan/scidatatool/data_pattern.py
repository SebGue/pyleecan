from __future__ import annotations

from importlib import import_module
from typing import Any

import numpy as np
from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.errors import NormError
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.scidatatool.data import Data
from pyleecan.scidatatool.utils.conversions import convert


class DataPattern(Data):
    """Class for axes defined as vectors

    Attributes
    ----------
    rebuild_indices : list or None
        Indices to rebuild complete axis
        Default: None
    unique_indices : list or None
        Indices which were taken from complete axis
        Default: None
    is_step : bool
        True if the axis is defined by step
        Default: True
    values : ndarray or None
        List or ndarray of the axis values
        Default: None
    is_components : bool
        True if the axis values are strings
        Default: False
    symmetries : dict
        Dictionary of the symmetries along each axis, used to reduce storage
        Default: {}
    values_whole : ndarray or None
        Complete axis
        Default: None
    is_overlay : bool
        True if axis must be used to overlay curves in plots
        Default: False
    """

    rebuild_indices: list[Any] | None = None
    """Indices to rebuild complete axis"""
    unique_indices: list[Any] | None = None
    """Indices which were taken from complete axis"""
    is_step: bool = True
    """True if the axis is defined by step"""
    values: NDArray | None = None
    """List or ndarray of the axis values"""
    is_components: bool = False
    """True if the axis values are strings"""
    symmetries: dict[str, Any] = Field(default_factory=dict)
    """Dictionary of the symmetries along each axis, used to reduce storage"""
    values_whole: NDArray | None = None
    """Complete axis"""
    is_overlay: bool = False
    """True if axis must be used to overlay curves in plots"""

    def get_length(self, is_pattern: bool = False, is_smallestperiod: bool = False):
        """Returns the length of the axis taking symmetries into account.
        Parameters
        ----------
        self: DataPattern
            a DataPattern object
        is_pattern: bool
            return length of pattern
        is_smallestperiod : bool
            True to consider only the smallest period (anti-period included)

        Returns
        -------
        Length of axis
        """
        if is_smallestperiod:
            return len(needed(self.values, "values"))
        elif is_pattern:
            return len(needed(self.values, "values"))
        else:
            return len(needed(self.rebuild_indices, "rebuild_indices"))

    def get_values(
        self,
        unit: str = "SI",
        is_oneperiod: bool = False,
        is_antiperiod: bool = False,
        is_smallestperiod: bool = False,
        is_pattern: bool = False,
        normalization: str | None = None,
        operation: str | None = None,
        is_real: bool = True,
        corr_unit=None,
        is_full: bool = False,
    ):
        """Returns the vector 'axis' taking symmetries into account.
        Parameters
        ----------
        self: DataPattern
            a DataPattern object
        unit: str
            requested unit
        is_oneperiod: bool
            return values on a single period (unused here)
        is_antiperiod: bool
            return values on a semi period (unused here)
        is_smallestperiod: bool
            return values on smallest available period (pattern here => is_pattern)
        is_pattern: bool
            return values on smallest available pattern
        normalization: str
            name of normalization to use
        operation: str
            name of the operation (e.g. "freqs_to_time")
        is_real : bool
            True if the signal is real (positive frequencies only)
        corr_unit : str, optional
            Unit of the values given to the method, if it is not the one of the object
        is_full : bool
            Not used (same arguments for all the axes)

        Returns
        -------
        Vector of axis values
        """
        # Rebuild pattern
        if is_smallestperiod or is_pattern:
            values = needed(self.values, "values")
        elif self.values_whole is not None:
            values = self.values_whole
        else:
            values = needed(self.values, "values")
            if self.rebuild_indices is not None:
                values = values[self.rebuild_indices]

        # fft/ifft
        if operation is not None:
            module = import_module("pyleecan.scidatatool.utils.conversions")
            func = getattr(module, operation)  # Conversion function
            values = np.array(func(values, is_real=is_real))

        if unit != "SI" and unit != self.unit:
            if unit in self.normalizations and normalization is None:
                normalization = unit
                unit = "SI"

        # Normalization
        if normalization is not None:
            if normalization in self.normalizations:
                if (
                    self.normalizations[normalization].unit == "SI"
                    or self.normalizations[normalization].unit == self.unit
                ):
                    # Axis is in the correct unit for the normalization
                    values = self.normalizations[normalization].normalize(values)
                else:
                    raise NormError("Normalization is not available in this unit")
            else:
                raise NormError("Normalization is not available")

        # Unit conversion
        if unit != "SI" and unit != self.unit:
            if corr_unit is not None:
                values = convert(values, corr_unit, unit)
            else:
                values = convert(values, self.unit, unit)

        return values

    def has_period(self):
        """Indicates if an axis has symmetries.
        Parameters
        ----------
        self: DataPattern
            a DataPatternobject
        Returns
        -------
        Boolean
        """

        return False
