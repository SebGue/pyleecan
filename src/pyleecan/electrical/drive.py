"""Abstract Drive class."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Drive(PyleecanModel):
    """Abstract Drive class

    Attributes
    ----------
    Umax : float
        Maximum RMS voltage of the Drive
        Unit: V; Default: 800; Minimum: 0
    Imax : float
        Maximum RMS current of the Drive
        Unit: A; Default: 800; Minimum: 0
    is_current : bool
        True to generate current waveform, False for voltage
        Default: False
    """

    Umax: float = Field(default=800, ge=0, json_schema_extra={"unit": "V"})
    """Maximum RMS voltage of the Drive"""
    Imax: float = Field(default=800, ge=0, json_schema_extra={"unit": "A"})
    """Maximum RMS current of the Drive"""
    is_current: bool = False
    """True to generate current waveform, False for voltage"""
