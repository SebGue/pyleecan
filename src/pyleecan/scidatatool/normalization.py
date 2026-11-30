from __future__ import annotations

from pyleecan._core.pyleecan_model import PyleecanModel


class Normalization(PyleecanModel):
    """Abstract class for normalizations

    Attributes
    ----------
    unit : str
        Normalization must be applied on axis values in this unit
        Default: "SI"
    """

    unit: str = "SI"
    """Normalization must be applied on axis values in this unit"""
