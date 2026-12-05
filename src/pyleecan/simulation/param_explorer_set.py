"""Define a parameter set (for parameter sweep) from a list."""

from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan.simulation.param_explorer import ParamExplorer


class ParamExplorerSet(ParamExplorer):
    """Define a parameter set (for parameter sweep) from a list

    Attributes
    ----------
    value : [] or None
        List containing the different parameter values to explore
        Default: []
    """

    value: list[Any] = Field(default_factory=list)
    """List containing the different parameter values to explore"""

    def get_max(self) -> float | None:
        """Return the maximum value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerSet
            a ParamExplorerSet object

        Returns
        -------
        max_value: float
            Maximum value of the ParamExplorer
        """

        if len(self.value) > 0 and isinstance(self.value[0], (int, float)):
            return max(self.value)
        else:
            return None

    def get_min(self) -> float | None:
        """Return the minimum value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerSet
            a ParamExplorerSet object

        Returns
        -------
        min_value: float
            Minimum value of the ParamExplorer
        """

        if len(self.value) > 0 and isinstance(self.value[0], (int, float)):
            return min(self.value)
        else:
            return None

    def get_N(self) -> int:
        """Return the number of value of the ParamExplorer

        Parameters
        ----------
        self : ParamExplorerSet
            a ParamExplorerSet object

        Returns
        -------
        N: int
            number of value of the ParamExplorer
        """

        return len(self.value)

    def get_value(self):
        """Return parameters values"""
        return self.value
