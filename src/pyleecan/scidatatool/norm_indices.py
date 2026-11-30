from __future__ import annotations

import numpy as np

from pyleecan.scidatatool.normalization import Normalization


class NormIndices(Normalization):
    """Return indices instead of axis values

    Attributes
    ----------
    """

    # Inlined from Methods.SciDataTool.Norm_indices.normalize
    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values
        Parameters
        ----------
        self: Norm_indices
            a Norm_indices object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        return np.array([i for i in range(len(values))])
