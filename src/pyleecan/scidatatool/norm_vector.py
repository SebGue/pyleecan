from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.check import needed
from pyleecan._core.errors import NormError
from pyleecan._core.pyleecan_model import NDArray
from pyleecan.scidatatool.normalization import Normalization

if TYPE_CHECKING:
    pass


class NormVector(Normalization):
    """Normalization by a given vector

    Attributes
    ----------
    vector : ndarray or None
        vector to replace axis values
        Default: None
    """

    vector: NDArray | None = None
    """vector to replace axis values"""

    # Inlined from Methods.SciDataTool.Norm_vector.normalize
    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values
        Parameters
        ----------
        self: Norm_vector
            a Norm_vector object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        vector = needed(self.vector, "vector")
        if len(values) != len(vector):
            raise NormError(
                "Normalization vector is not the same length as axis, cannot normalize"
            )
        else:
            return self.vector
