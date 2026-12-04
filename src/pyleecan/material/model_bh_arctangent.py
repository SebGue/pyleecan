from __future__ import annotations

from pydantic import Field

from pyleecan.material.model_bh import ModelBH


class ModelBH_arctangent(ModelBH):
    """Abstract class for BH curve model"""

    k: float | None = Field(default=None, json_schema_extra={"unit": "T"})
    """BH curve parameter"""
    mu_a: float | None = None
    """Saturation permeability parameter"""
