"""Return indices instead of axis values."""

from __future__ import annotations

import numpy as np

from pyleecan.scidatatool.normalization import Normalization


class NormIndices(Normalization):
    """Return indices instead of axis values

    Attributes
    ----------
    """

    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values
        Parameters
        ----------
        self: NormIndices
            a NormIndices object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        return np.array([i for i in range(len(values))])
