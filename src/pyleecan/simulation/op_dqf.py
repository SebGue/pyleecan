"""Operating Point defined in DQH frame for WRSM."""

from __future__ import annotations

from pydantic import Field

from pyleecan.simulation.op_dq import OPdq


class OPdqf(OPdq):
    """Operating Point defined in DQH frame for WRSM.

    Attributes
    ----------
    If_ref : float or None, default None
        DC rotor current [Arms]
    """

    If_ref: float | None = None
    """DC rotor current [Arms]"""

    def _get_load(self) -> dict[str, float | None]:
        """Currents of the operating point (rotor current included), or its voltages when they are not given."""
        return super()._get_load() | {"If": self.If_ref}
