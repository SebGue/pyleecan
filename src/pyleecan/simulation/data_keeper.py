"""Class for defining data to keep on a multi-simulation."""

from __future__ import annotations

from typing import Any, Callable, ClassVar

from pydantic import Field

from pyleecan._core.functions import legacy_function_source
from pyleecan._core.pyleecan_model import PyleecanModel


class DataKeeper(PyleecanModel):
    """Class for defining data to keep on a multi-simulation.

    Attributes
    ----------
    name : str, default ""
        Data name
    symbol : str, default ""
        Data symbol
    unit : str, default ""
        Data unit
    keeper : function or None, default None
        Function that takes an Output in argument and return a value
    error_keeper : function or None, default None
        Function that takes a Simulation in argument and returns a value, this attribute enables to handle errors and to put NaN values in the result matrices
    result : list, default []
        List containing datakeeper results for each simulation
    result_ref : Any, default None
        Result for the reference simulation
    physic : str or None, default None
        Physic of the tracked quantity
    """

    name: str = ""
    """Data name"""
    symbol: str = ""
    """Data symbol"""
    unit: str = ""
    """Data unit"""
    keeper: Callable[..., Any] | None = None
    """Function that takes an Output in argument and return a value"""
    error_keeper: Callable[..., Any] | None = None
    """Function that takes a Simulation in argument and returns a value, this attribute enables to handle errors and to put NaN values in the result matrices"""
    result: list[Any] = Field(default_factory=list)
    """List containing datakeeper results for each simulation"""
    result_ref: Any = None
    """Result for the reference simulation"""
    physic: str | None = None
    """Physic of the tracked quantity"""

    _custom_setters: ClassVar[tuple[str, ...]] = ("keeper",)
    """Fields set by a custom setter (_set_<field>)"""

    def _set_keeper(self, value) -> None:
        """Setter of keeper.

        A callable, the source of a lambda (numpy usable as np, sqrt and pi), the
        path to a python file (with a wildcard: "<PARAM_DIR>/keeper.py") or a path
        in the simulation ("simu.machine.rotor.slot.W0", as the legacy setter).
        The field keeps the function with its source (SourceFunction, saved by
        its source).

        Parameters
        ----------
        self : DataKeeper
            A DataKeeper object
        value : callable or str or None
            Function extracting the kept data from an output
        """
        self.keeper = legacy_function_source(value, "setter")
