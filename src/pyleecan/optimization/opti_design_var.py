"""Abstract class for OptiDesignVar (Optimization)."""

from __future__ import annotations

from copy import deepcopy
from functools import partial
from typing import Any, Callable

from pydantic import Field

from pyleecan.simulation.param_explorer import ParamExplorer


class OptiDesignVar(ParamExplorer):
    """Abstract class for OptiDesignVar (Optimization)

    Attributes
    ----------
    space : list
        Space of the variable
        Default: [0, 1]
    get_value : function or None
        Function of the space to initiate the variable
        Default: None
    """

    space: list[Any] = Field(default_factory=partial(deepcopy, [0, 1]))
    """Space of the variable"""
    get_value: Callable[..., Any] | None = None
    """Function of the space to initiate the variable"""
