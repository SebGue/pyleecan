"""Abstract class for BH curve model."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class ModelBH_exponential(PyleecanModel):
    """Abstract class for BH curve model

    Attributes
    ----------
    Bs : float or None
        BH curve parameter
        Unit: T; Default: None
    mu_a : float or None
        Saturation permeability parameter
        Default: None
    """

    Bs: float | None = Field(default=None, json_schema_extra={"unit": "T"})
    """BH curve parameter"""
    mu_a: float | None = None
    """Saturation permeability parameter"""
