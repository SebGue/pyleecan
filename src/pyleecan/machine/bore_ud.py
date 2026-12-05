"""User Defined Bore shape."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan.geometry.line import Line
from pyleecan.machine.bore import Bore

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination


class BoreUD(Bore):
    """User Defined Bore shape

    Attributes
    ----------
    line_list : [Line] or None
        List of line to draw the full bore
        Default: []
    sym : int
        Symmetry factor (1= full machine, 2= half of the machine...)
        Default: 1; Minimum: 1
    name : str
        Name of the bore (for save)
        Default: ""
    """

    line_list: list[Line] = Field(default_factory=list)
    """List of line to draw the full bore"""
    sym: int = Field(default=1, ge=1)
    """Symmetry factor (1= full machine, 2= half of the machine...)"""
    name: str = ""
    """Name of the bore (for save)"""

    def comp_periodicity_spatial(self) -> tuple[int, bool]:
        """Compute the periodicity factor of the Bore

        Parameters
        ----------
        self : BoreUD
            A BoreUD object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the bore
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        return self.sym, False

    def get_bore_line(self, label=None, *, lam: Lamination) -> list:
        """Return the bore line description

        Parameters
        ----------
        self : BoreUD
            A BoreUD object
        label : str, optional
            Label to set on the lines
        lam : Lamination
            Lamination holding the bore

        Returns
        -------
        bore_list : list
            List of bore lines
        """

        if label is not None:
            for line in self.line_list:
                line.label = label

        return self.line_list
