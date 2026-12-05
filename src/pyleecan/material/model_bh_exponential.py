"""Abstract class for BH curve model."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class ModelBH_exponential(PyleecanModel):
    """Abstract class for BH curve model.

    Attributes
    ----------
    Bs : float or None, default None
        BH curve parameter [T]
    mu_a : float or None, default None
        Saturation permeability parameter
    """

    Bs: float | None = None
    """BH curve parameter [T]"""
    mu_a: float | None = None
    """Saturation permeability parameter"""
