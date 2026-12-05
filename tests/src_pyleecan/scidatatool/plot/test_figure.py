"""Figures (scidatatool/plot/figure.py)."""

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.patches import Circle, Polygon, Rectangle

from pyleecan import load_machine
from pyleecan.scidatatool.plot.figure import add_patch

PATCHES = {
    "polygon": lambda: Polygon(np.array([[0, 1], [3, -2], [5, 8]])),
    "nan": lambda: Polygon(np.array([[0, 1], [np.nan, 2], [5, 8]])),
    "empty": lambda: Polygon(np.zeros((0, 2))),
    "circle": lambda: Circle((1, 2), 3),
    "rectangle": lambda: Rectangle((1, 2), 3, 4),
}


def limits(add, patches):
    _, ax = plt.subplots()
    for patch in patches:
        add(ax, patch)
    ax.autoscale_view()
    result = [*ax.dataLim.extents, *ax.get_xlim(), *ax.get_ylim()]
    ax.relim()
    return [*result, *ax.dataLim.extents], [type(patch) for patch in ax.patches]


@pytest.mark.parametrize("name", PATCHES)
def test_add_patch(name):
    """Same limits and patches as matplotlib."""
    for first in ((), (Circle((0, 0), 0.5),)):
        patches = [*first, PATCHES[name]()]
        expected = limits(lambda ax, patch: ax.add_patch(patch), patches)
        patches = [*(Circle((0, 0), 0.5) for _ in first), PATCHES[name]()]
        result = limits(add_patch, patches)
        np.testing.assert_array_equal(result[0], expected[0])
        assert result[1] == expected[1]


def test_machine_limits(monkeypatch):
    machine = load_machine("Toyota_Prius")
    _, ax = machine.plot(is_show_fig=False)
    monkeypatch.setattr(
        "pyleecan.machine.machine.add_patch", lambda ax, patch: ax.add_patch(patch)
    )
    monkeypatch.setattr(
        "pyleecan.machine.lam_slot_wind.add_patch",
        lambda ax, patch: ax.add_patch(patch),
    )
    _, expected = machine.plot(is_show_fig=False)
    np.testing.assert_allclose(ax.dataLim.extents, expected.dataLim.extents)
    assert ax.get_xlim() == expected.get_xlim()
    assert len(ax.patches) == len(expected.patches)
