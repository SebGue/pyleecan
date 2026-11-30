# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/BoreUD.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pydantic import Field

from pyleecan.Classes_pydantic.geometry.line import Line
from pyleecan.Classes_pydantic.machine.bore import Bore

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.machine.lamination import Lamination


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

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.BoreUD.comp_periodicity_spatial
    def comp_periodicity_spatial(self) -> tuple[int | None, bool]:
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

    # Inlined from Methods.Machine.BoreUD.get_bore_line
    def get_bore_line(self, label=None, lam: Lamination | None = None) -> list:
        """Return the bore line description

        Parameters
        ----------
        self : BoreUD
            A BoreUD object
        lam : Lamination, optional
            Lamination holding the bore (default: the parent)

        Returns
        -------
        bore_list : list
            List of bore lines
        """

        if label is not None:
            for line in self.line_list:
                line.label = label

        return self.line_list
