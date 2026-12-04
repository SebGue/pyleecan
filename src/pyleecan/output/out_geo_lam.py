from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray, PyleecanModel


class OutGeoLam(PyleecanModel):
    """Gather the geometrical and the global outputs of a lamination

    Attributes
    ----------
    name_phase : list or None
        Name of the phases of the winding (if any)
        Default: None
    BH_curve : ndarray or None
        B(H) curve (two columns matrix, H and B(H))
        Default: None
    Ksfill : float or None
        Slot fill factor
        Default: None
    S_slot : float or None
        Slot surface
        Unit: m^2; Default: None
    S_slot_wind : float or None
        Slot winding surface
        Unit: m^2; Default: None
    S_wind_act : float or None
        Conductor active surface
        Unit: m^2; Default: None
    per_a : int or None
        Number of spatial periodicities of the lamination
        Default: None
    is_antiper_a : bool or None
        True if an spatial anti-periodicity is possible after the periodicities
        Default: None
    per_t : int or None
        Number of time periodicities of the lamination
        Default: None
    is_antiper_t : bool or None
        True if an time anti-periodicity is possible after the periodicities
        Default: None
    """

    name_phase: list[Any] | None = None
    BH_curve: NDArray | None = None
    Ksfill: float | None = None
    S_slot: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    S_slot_wind: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    S_wind_act: float | None = Field(default=None, json_schema_extra={"unit": "m^2"})
    per_a: int | None = None
    is_antiper_a: bool | None = None
    per_t: int | None = None
    is_antiper_t: bool | None = None
