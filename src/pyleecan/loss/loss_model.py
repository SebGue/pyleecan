from __future__ import annotations

from typing import Any

from pyleecan._core.pyleecan_model import PyleecanModel


class LossModel(PyleecanModel):
    """Abstract Loss Model Class

    Attributes
    ----------
    name : str
        Name of the loss simulation (has to be unique)
        Default: ""
    group : str
        Group in which the loss will be computed
        Default: ""
    coeff_dict : dict or None
        dict of coefficients to compute losses with respect to frequency
        Default: None
    """

    name: str = ""
    """Name of the loss simulation (has to be unique)"""
    group: str = ""
    """Group in which the loss will be computed"""
    coeff_dict: dict[str, Any] | None = None
    """dict of coefficients to compute losses with respect to frequency"""
