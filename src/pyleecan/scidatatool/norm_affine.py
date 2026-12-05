"""Affine function normalization (slope x axis + offset)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan.scidatatool.normalization import Normalization

if TYPE_CHECKING:
    import numpy as np


class NormAffine(Normalization):
    """Affine function normalization (slope x axis + offset).

    Attributes
    ----------
    slope : float, default 1
        Slope of the axis function
    offset : float, default 0
        Offset of the axis function
    """

    slope: float = 1
    """Slope of the axis function"""
    offset: float = 0
    """Offset of the axis function"""

    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values.

        Parameters
        ----------
        self: NormAffine
            a NormAffine object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        return values * self.slope + self.offset
