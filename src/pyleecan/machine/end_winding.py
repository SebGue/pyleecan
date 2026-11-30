from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.pyleecan_model import PyleecanModel

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination
    from pyleecan.machine.winding import Winding


class EndWinding(PyleecanModel):
    """Abstract Class of the machine's end winding

    Attributes
    ----------
    Lew_enforced : float or None
        Enforced end-winding lekage inductance
        Unit: H; Default: 0; Minimum: 0
    """

    Lew_enforced: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "H"})
    """Enforced end-winding lekage inductance"""

    # Inlined from Methods.Machine.EndWinding.comp_inductance
    def comp_inductance(self, *, winding: Winding, lam: Lamination) -> float:
        """Return the enforced end winding inductance

        Parameters
        ----------
        self: EndWinding
            A EndWinding object
        winding : Winding
            Winding holding the object
        lam : Lamination
            Lamination of the winding

        Returns
        -------
        Lew : float
            end winding inductance [H]
        """

        return needed(self.Lew_enforced, "Lew_enforced")

    # Inlined from Methods.Machine.EndWinding.comp_length
    def comp_length(self, *, winding: Winding, lam: Lamination) -> float:
        """Compute the end winding conductor length on one side for a half-turn
        excluding the straight conductor length outside of the lamination (winding.Lewout).
        Since this is the abstract class method the actual length returned will be zero.

        Parameters
        ----------
        self: EndWinding
            A EndWinding object
        winding : Winding
            Winding holding the object
        lam : Lamination
            Lamination of the winding
        Returns
        -------
        end_wind_length : float
            End-winding length on one side for a half-turn [m].
        """

        return 0
