"""Magnet: material, magnetization and axial segments."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.material.material import Material

if TYPE_CHECKING:
    from pyleecan.machine.lamination import Lamination


class Magnet(PyleecanModel):
    """Magnet: material, magnetization and axial segments

    Attributes
    ----------
    mat_type : Material or None
        The Magnet material
        Default: Material()
    type_magnetization : int
        Permanent magnet magnetization type: 0 for radial, 1 for parallel, 2 for Hallbach, 3 Tangential
        Default: 0; Minimum: 0; Maximum: 3
    Lmag : float or None
        Magnet axial length (None: the length of the lamination)
        Unit: m; Default: 0.95; Minimum: 0
    Nseg : int
        Number of segments
        Default: 1; Minimum: 1
    """

    mat_type: Material = Field(default_factory=lambda: Material())
    """The Magnet material"""
    type_magnetization: int = Field(default=0, ge=0, le=3)
    """Permanent magnet magnetization type: 0 for radial, 1 for parallel, 2 for Hallbach, 3 Tangential"""
    Lmag: float | None = Field(default=0.95, ge=0, json_schema_extra={"unit": "m"})
    """Magnet axial length (None: the length of the lamination)"""
    Nseg: int = Field(default=1, ge=1)
    """Number of segments"""

    def comp_length(self, *, lam: Lamination) -> float:
        """Axial length of the magnet: Lmag, or the length of the lamination

        Parameters
        ----------
        lam : Lamination
            Lamination of the magnet

        Returns
        -------
        Lmag : float
            Axial length [m]
        """
        return lam.L1 if self.Lmag is None else self.Lmag
