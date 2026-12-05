"""Expected value of a result of a use case, with its tolerance and its source."""

from __future__ import annotations

from typing import Any, Literal

import numpy as np

from pyleecan._core.pyleecan_model import PyleecanModel


class Reference(PyleecanModel):
    """Expected value of a result of a use case, with its tolerance and its source

    Attributes
    ----------
    name : str
        Result compared: a name of the values of the result, or a path in them ("grid.Tem_av")
        Default: ""
    value : Any
        Expected value (number or array)
        Default: None
    rtol : float
        Relative tolerance
        Default: 0.01
    atol : float
        Absolute tolerance
        Default: 0
    source : str
        Where the value comes from (publication, other code, measures, analytical, previous run)
        Default: ""
    fidelity : str or None
        Fidelity of the use case the value is for ("full", "fast"), None for both
        Default: None
    """

    name: str = ""
    """Result compared: a name of the values of the result, or a path in them ("grid.Tem_av")"""
    value: Any = None
    """Expected value (number or array)"""
    rtol: float = 0.01
    """Relative tolerance"""
    atol: float = 0
    """Absolute tolerance"""
    source: str = ""
    """Where the value comes from (publication, other code, measures, analytical, previous run)"""
    fidelity: Literal["full", "fast"] | None = None
    """Fidelity of the use case the value is for ("full", "fast"), None for both"""

    def error(self, value) -> float:
        """Largest relative difference between a value and the expected one

        Parameters
        ----------
        self : Reference
            a Reference object
        value : float or ndarray
            Value of the result

        Returns
        -------
        error : float
            ``max(abs(value - expected)) / max(abs(expected))`` (the absolute difference if the expected value is 0)
        """
        return relative_error(value, self.value)

    def is_close(self, value) -> bool:
        """True if a value is the expected one, within the tolerances (``numpy.allclose``)

        Parameters
        ----------
        self : Reference
            a Reference object
        value : float or ndarray
            Value of the result

        Returns
        -------
        is_close : bool
            True if every value is within ``atol + rtol * abs(expected)``
        """
        return bool(np.allclose(value, self.value, rtol=self.rtol, atol=self.atol))


def relative_error(value, expected) -> float:
    """``max(abs(value - expected)) / max(abs(expected))``, the absolute difference if the expected value is 0

    Parameters
    ----------
    value : float or ndarray
        Value
    expected : float or ndarray
        Expected value

    Returns
    -------
    error : float
        Largest relative difference
    """
    value, expected = np.asarray(value, dtype=float), np.asarray(expected, dtype=float)
    difference = float(np.max(np.abs(value - expected)))
    scale = float(np.max(np.abs(expected)))
    return difference / scale if scale > 0 else difference
