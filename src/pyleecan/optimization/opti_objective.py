"""Class to distinguish normal DataKeeper from optimization objectives."""

from __future__ import annotations

from pyleecan.simulation.data_keeper import DataKeeper


class OptiObjective(DataKeeper):
    """Class to distinguish normal DataKeeper from optimization objectives

    Attributes
    ----------
    """
