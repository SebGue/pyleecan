"""Abstract Drive class."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Drive(PyleecanModel):
    """Abstract Drive class

    Attributes
    ----------
    Umax : float, unit V, default 800, minimum 0
        Maximum RMS voltage of the Drive
    Imax : float, unit A, default 800, minimum 0
        Maximum RMS current of the Drive
    is_current : bool, default False
        True to generate current waveform, False for voltage
    """

    Umax: float = Field(default=800, ge=0, json_schema_extra={"unit": "V"})
    """Maximum RMS voltage of the Drive"""
    Imax: float = Field(default=800, ge=0, json_schema_extra={"unit": "A"})
    """Maximum RMS current of the Drive"""
    is_current: bool = False
    """True to generate current waveform, False for voltage"""
