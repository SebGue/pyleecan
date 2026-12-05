"""Mechanical model: its sub-models (stress, later the modal analysis, vibrations and noise) and its losses."""

from __future__ import annotations

from typing import TYPE_CHECKING

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.mechanics.stress import Stress

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class Mechanics(PyleecanModel):
    """Mechanical model: its sub-models (stress, later the modal analysis, vibrations and noise) and its losses

    Attributes
    ----------
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Mechanics"
    stress : Stress or None
        Stress model (StressElmer...): deformations and stresses of the machine; None: not computed
        Default: None
    """

    logger_name: str = "Pyleecan.Mechanics"
    """Name of the logger to use"""
    stress: Stress | None = None
    """Stress model (StressElmer...): deformations and stresses of the machine; None: not computed"""

    def run(self, *, output: Output) -> None:
        """Run the sub-models of the mechanical model

        Parameters
        ----------
        self : Mechanics
            a Mechanics object
        output : Output
            Output of the simulation
        """
        if self.stress is not None:
            self.stress.run(output=output)
