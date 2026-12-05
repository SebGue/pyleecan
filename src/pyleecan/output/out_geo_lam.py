"""Gather the geometrical and the global outputs of a lamination."""

from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray, PyleecanModel


class OutGeoLam(PyleecanModel):
    """Gather the geometrical and the global outputs of a lamination.

    Attributes
    ----------
    name_phase : list or None, default None
        Name of the phases of the winding (if any)
    BH_curve : ndarray or None, default None
        B(H) curve (two columns matrix, H and B(H))
    Ksfill : float or None, default None
        Slot fill factor
    S_slot : float or None, default None
        Slot surface [m^2]
    S_slot_wind : float or None, default None
        Slot winding surface [m^2]
    S_wind_act : float or None, default None
        Conductor active surface [m^2]
    per_a : int or None, default None
        Number of spatial periodicities of the lamination
    is_antiper_a : bool or None, default None
        True if an spatial anti-periodicity is possible after the periodicities
    per_t : int or None, default None
        Number of time periodicities of the lamination
    is_antiper_t : bool or None, default None
        True if an time anti-periodicity is possible after the periodicities
    """

    name_phase: list[Any] | None = None
    """Name of the phases of the winding (if any)"""
    BH_curve: NDArray | None = None
    """B(H) curve (two columns matrix, H and B(H))"""
    Ksfill: float | None = None
    """Slot fill factor"""
    S_slot: float | None = None
    """Slot surface [m^2]"""
    S_slot_wind: float | None = None
    """Slot winding surface [m^2]"""
    S_wind_act: float | None = None
    """Conductor active surface [m^2]"""
    per_a: int | None = None
    """Number of spatial periodicities of the lamination"""
    is_antiper_a: bool | None = None
    """True if an spatial anti-periodicity is possible after the periodicities"""
    per_t: int | None = None
    """Number of time periodicities of the lamination"""
    is_antiper_t: bool | None = None
    """True if an time anti-periodicity is possible after the periodicities"""
