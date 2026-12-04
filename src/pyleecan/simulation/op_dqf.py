from __future__ import annotations

from pydantic import Field

from pyleecan.simulation.op_dq import OPdq


class OPdqf(OPdq):
    """Operating Point defined in DQH frame for WRSM"""

    If_ref: float | None = Field(default=None, json_schema_extra={"unit": "Arms"})
    """DC rotor current"""
