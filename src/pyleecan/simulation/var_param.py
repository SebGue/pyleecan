"""Handle multisimulation by varying parameters."""

from __future__ import annotations

from typing import ClassVar

from pydantic import Field

from pyleecan.simulation.param_explorer import ParamExplorer
from pyleecan.simulation.var_simu import VarSimu


class VarParam(VarSimu):
    """Handle multisimulation by varying parameters

    Attributes
    ----------
    paramexplorer_list : [ParamExplorer] or None
        List containing ParamSetter to define every simulation
        Default: []
    """

    NAME: ClassVar = "Parameter Sweep"
    """Name of the multi-simulation in the messages and outputs"""

    paramexplorer_list: list[ParamExplorer] = Field(default_factory=list)
    """List containing ParamSetter to define every simulation"""
