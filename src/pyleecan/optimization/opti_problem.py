"""Multi-objectives optimization problem with some constraints."""

from __future__ import annotations

from typing import Any, Callable

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.optimization.opti_constraint import OptiConstraint
from pyleecan.optimization.opti_design_var import OptiDesignVar
from pyleecan.optimization.opti_objective import OptiObjective
from pyleecan.simulation.data_keeper import DataKeeper
from pyleecan.simulation.simulation import Simulation


class OptiProblem(PyleecanModel):
    """Multi-objectives optimization problem with some constraints

    Attributes
    ----------
    simu : Simulation, default Simulation()
        Default simulation
    design_var : [OptiDesignVar], default []
        List of design variables
    obj_func : [OptiObjective], default []
        List of objective functions
    eval_func : function or None, default None
        Function to evaluate before computing obj function and constraints
    constraint : [OptiConstraint], default []
        List containing the constraints
    preprocessing : function or None, default None
        Function to execute a preprocessing on the simulation right before it is run.
    datakeeper_list : [DataKeeper], default []
        List of DataKeepers to run on every output
    """

    simu: Simulation = Field(default_factory=lambda: Simulation())
    """Default simulation"""
    design_var: list[OptiDesignVar] = Field(default_factory=list)
    """List of design variables"""
    obj_func: list[OptiObjective] = Field(default_factory=list)
    """List of objective functions"""
    eval_func: Callable[..., Any] | None = None
    """Function to evaluate before computing obj function and constraints"""
    constraint: list[OptiConstraint] = Field(default_factory=list)
    """List containing the constraints"""
    preprocessing: Callable[..., Any] | None = None
    """Function to execute a preprocessing on the simulation right before it is run."""
    datakeeper_list: list[DataKeeper] = Field(default_factory=list)
    """List of DataKeepers to run on every output"""
