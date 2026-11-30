# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/MachineUD.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.machine.machine import Machine


class MachineUD(Machine):
    """User defined Machine with multiple Laminations

    Attributes
    ----------
    lam_list : [Lamination] or None
        List of Lamination
        Default: []
    is_sync : bool
        True if the machine should be handled as a Synchronous machine
        Default: True
    """

    lam_list: list[Lamination] = Field(default_factory=list)
    """List of Lamination"""
    is_sync: bool = True
    """True if the machine should be handled as a Synchronous machine"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.MachineUD.build_geometry
    def build_geometry(
        self, sym: int = 1, alpha: float = 0, delta: complex = 0
    ) -> list:
        """Build the geometry of the machine

        Parameters
        ----------
        self : MachineUD
            MachineUD object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the lamination

        """
        surf_list = []

        if self.frame is not None:
            surf_list.extend(
                self.frame.build_geometry(
                    sym=sym, alpha=alpha, delta=delta, machine=self
                )
            )

        for lam in self.lam_list:
            surf_list.extend(
                lam.build_geometry(sym=sym, alpha=alpha, delta=delta, machine=self)
            )

        if self.shaft is not None:
            surf_list.extend(
                self.shaft.build_geometry(sym=sym, alpha=alpha, delta=delta)
            )

        return surf_list

    # Inlined from Methods.Machine.MachineUD.is_synchronous
    def is_synchronous(self) -> bool:
        """Return if a machine is synchronous or not

        Parameters
        ----------
        self : MachineUD
            A MachineUD

        Returns
        -------
        is_synchronous: bool
            User Defined machine are synchronous according to is_sync

        """
        return self.is_sync
