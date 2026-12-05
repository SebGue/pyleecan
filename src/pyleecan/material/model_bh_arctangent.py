"""Abstract class for BH curve model."""

from __future__ import annotations

from pydantic import Field

from pyleecan.material.model_bh import ModelBH


class ModelBH_arctangent(ModelBH):
    """Abstract class for BH curve model.

    Attributes
    ----------
    k : float or None, default None
        BH curve parameter [T]
    mu_a : float or None, default None
        Saturation permeability parameter
    """

    k: float | None = None
    """BH curve parameter [T]"""
    mu_a: float | None = None
    """Saturation permeability parameter"""
