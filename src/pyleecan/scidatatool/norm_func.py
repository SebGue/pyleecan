from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable

from pyleecan._core.check import needed
from pyleecan.scidatatool.normalization import Normalization

if TYPE_CHECKING:
    import numpy as np


class NormFunc(Normalization):
    """Function normalization (lambda x: function(axis))

    Attributes
    ----------
    function : function or None
        function to apply
        Default: None
    """

    function: Callable[..., Any] | None = None
    """function to apply"""

    # Inlined from Methods.SciDataTool.Norm_func.normalize
    def normalize(
        self,
        values: np.ndarray,
    ):
        """Normalizes axis values
        Parameters
        ----------
        self: Norm_func
            a Norm_func object
        values: ndarray
            axis values
        Returns
        -------
        Vector of axis values
        """
        return needed(self.function, "function")(values)
