from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray, PyleecanModel


class OutGeoLam(PyleecanModel):
    """Gather the geometrical and the global outputs of a lamination"""

    name_phase: list[Any] | None = None
    """Name of the phases of the winding (if any)"""
    BH_curve: NDArray | None = None
    """B(H) curve (two columns matrix, H and B(H))"""
    Ksfill: float | None = None
    """Slot fill factor"""
    S_slot: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    """Slot surface"""
    S_slot_wind: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    """Slot winding surface"""
    S_wind_act: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    """Conductor active surface"""
    per_a: int | None = None
    """Number of spatial periodicities of the lamination"""
    is_antiper_a: bool | None = None
    """True if an spatial anti-periodicity is possible after the periodicities"""
    per_t: int | None = None
    """Number of time periodicities of the lamination"""
    is_antiper_t: bool | None = None
    """True if an time anti-periodicity is possible after the periodicities"""
