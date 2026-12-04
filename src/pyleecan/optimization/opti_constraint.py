from __future__ import annotations

from pyleecan.simulation.data_keeper import DataKeeper


class OptiConstraint(DataKeeper):
    """Constraint of the optimization problem"""

    type_const: str = "<="
    """Type of comparison ( "==", "<=", ">=", "<",">")"""
    value: float = 0
    """Value to compare"""
