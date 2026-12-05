"""Constraint of the optimization problem."""

from __future__ import annotations

from pyleecan.simulation.data_keeper import DataKeeper


class OptiConstraint(DataKeeper):
    """Constraint of the optimization problem

    Attributes
    ----------
    type_const : str
        Type of comparison ( "==", "<=", ">=", "<",">")
        Default: "<="
    value : float
        Value to compare
        Default: 0
    """

    type_const: str = "<="
    """Type of comparison ( "==", "<=", ">=", "<",">")"""
    value: float = 0
    """Value to compare"""
