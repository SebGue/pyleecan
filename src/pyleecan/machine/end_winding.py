# Experimental pydantic model generated from Generator/ClassesRef/Machine/EndWinding.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pydantic import Field

from pyleecan._core.legacy_model import LegacyModel

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination
    from pyleecan.machine.winding import Winding


class EndWinding(LegacyModel):
    """Abstract Class of the machine's end winding

    Attributes
    ----------
    Lew_enforced : float or None
        Enforced end-winding lekage inductance
        Unit: H; Default: 0; Minimum: 0
    """

    Lew_enforced: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "H"})
    """Enforced end-winding lekage inductance"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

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

        return self.Lew_enforced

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
