from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.pyleecan_model import NDArray
from pyleecan.import_data.import_matrix import ImportMatrix

if TYPE_CHECKING:
    pass


class ImportMatrixVal(ImportMatrix):
    """Import directly the value from the object

    Attributes
    ----------
    value : ndarray or None
        The matrix to return
        Default: None
    """

    value: NDArray | None = None
    """The matrix to return"""

    # Inlined from Methods.Import.ImportMatrixVal.get_data
    def get_data(self) -> np.ndarray:
        """Return the object's matrix

        Parameters
        ----------
        self : ImportMatrixVal
            An ImportMatrixVal object

        Returns
        -------
        matrix: ndarray
            The object's matrix

        """

        if self.value is None:  # No data (material without B(H) curve)
            return None  # ty: ignore[invalid-return-type]
        return self.edit_matrix(self.value)
