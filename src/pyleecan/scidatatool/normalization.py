from __future__ import annotations

from pyleecan._core.legacy_model import LegacyModel


class Normalization(LegacyModel):
    """Abstract class for normalizations

    Attributes
    ----------
    unit : str
        Normalization must be applied on axis values in this unit
        Default: "SI"
    """

    unit: str = "SI"
    """Normalization must be applied on axis values in this unit"""
