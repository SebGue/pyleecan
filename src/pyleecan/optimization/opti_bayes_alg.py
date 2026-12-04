from __future__ import annotations

from pydantic import Field

from pyleecan.optimization.opti_solver import OptiSolver


class OptiBayesAlg(OptiSolver):
    """Bayesian algorithm class"""

    nb_iter: int = Field(default=15, ge=1)
    """Number of iterations"""
    nb_start: int = Field(default=300, ge=1)
    """Number of starting points"""
    criterion: str = "PI"
    """Point selection criteria"""
    kernel: int = Field(default=0, ge=0, le=0)
    """Type of kernel"""
