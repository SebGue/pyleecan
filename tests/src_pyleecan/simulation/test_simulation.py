"""Simulation: fields of the base class."""

from pyleecan import load
from pyleecan.simulation.simu1 import Simu1


def test_layer():
    """Top simulation: layer 0 by default, a None of a file loads as 0."""
    assert Simu1().layer == 0
    assert load({"__class__": "Simu1", "layer": None}).layer == 0
