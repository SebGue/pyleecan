"""Abstract Drive class."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Drive(PyleecanModel):
    """Abstract Drive class.

    Attributes
    ----------
    Umax : float, default 800, minimum 0
        Maximum RMS voltage of the Drive [V]
    Imax : float, default 800, minimum 0
        Maximum RMS current of the Drive [A]
    is_current : bool, default False
        True to generate current waveform, False for voltage
    """

    Umax: float = Field(default=800, ge=0)
    """Maximum RMS voltage of the Drive [V]"""
    Imax: float = Field(default=800, ge=0)
    """Maximum RMS current of the Drive [A]"""
    is_current: bool = False
    """True to generate current waveform, False for voltage"""
