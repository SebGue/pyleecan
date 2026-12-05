"""Optimization solver class."""

from __future__ import annotations

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.optimization.opti_problem import OptiProblem
from pyleecan.output.xoutput import XOutput


class OptiSolver(PyleecanModel):
    """Optimization solver class

    Attributes
    ----------
    problem : OptiProblem
        Problem to solve
        Default: OptiProblem()
    xoutput : XOutput or None
        Optimization results containing every output
        Default: XOutput()
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.OptiSolver"
    is_keep_all_output : bool
        Boolean to keep every output
        Default: False
    """

    problem: OptiProblem = Field(default_factory=lambda: OptiProblem())
    """Problem to solve"""
    xoutput: XOutput = Field(default_factory=lambda: XOutput())
    """Optimization results containing every output"""
    logger_name: str = "Pyleecan.OptiSolver"
    """Name of the logger to use"""
    is_keep_all_output: bool = False
    """Boolean to keep every output"""

    def plot_pareto(
        self,
        x_symbol: str,
        y_symbol: str,
        c_symbol: str | None = None,
        cmap=None,
        ax=None,
        title=None,
        grid: bool = False,
        is_show_fig: bool = True,
        save_path: str | None = None,
    ):
        """Plot the pareto front for 2 objective functions (in the daughter classes)."""
        raise NotImplementedError(f"{type(self).__name__} does not plot a pareto front")
