# v2
# Experimental pydantic model generated from Generator/ClassesRef/SciDataTool/Norm_func.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, ClassVar

from pyleecan.Classes_pydantic.scidatatool.normalization import Normalization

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

    _package: ClassVar[str] = "SciDataTool"
    """Name of the package of the legacy class module"""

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
        return self.function(values)
