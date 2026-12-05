"""Normalization with a reference value (values/ref)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan.scidatatool.normalization import Normalization

if TYPE_CHECKING:
    import numpy as np


class NormRef(Normalization):
    """Normalization with a reference value (values/ref).

    Attributes
    ----------
    ref : float, default 1
        Reference value
    """

    ref: float = 1
    """Reference value"""

    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values.

        Parameters
        ----------
        self: NormRef
            a NormRef object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        return values / self.ref
