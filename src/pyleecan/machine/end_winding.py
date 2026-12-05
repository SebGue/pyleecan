"""Abstract Class of the machine's end winding."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination
    from pyleecan.machine.winding import Winding


class EndWinding(PyleecanModel):
    """Abstract Class of the machine's end winding

    Attributes
    ----------
    Lew_enforced : float
        Enforced end-winding lekage inductance (None in a file: 0)
        Unit: H; Default: 0; Minimum: 0
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("Lew_enforced",)
    """Fields whose None in a file means their default value"""

    Lew_enforced: float = Field(default=0, ge=0, json_schema_extra={"unit": "H"})
    """Enforced end-winding lekage inductance (None in a file: 0)"""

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

        return self.Lew_enforced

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
