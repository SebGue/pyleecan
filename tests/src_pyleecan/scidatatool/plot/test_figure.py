"""Figures (scidatatool/plot/figure.py)."""

import sys
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.artist import Artist
from matplotlib.patches import Circle, Polygon, Rectangle

from pyleecan import load_machine
from pyleecan.scidatatool.plot.figure import add_patch, show_fig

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


class FakeMarimo(SimpleNamespace):
    """The parts of marimo used by show_fig."""

    def __init__(self, in_notebook):
        outputs = []
        super().__init__(
            outputs=outputs,
            running_in_notebook=lambda: in_notebook,
            output=SimpleNamespace(append=outputs.append),
            mpl=SimpleNamespace(interactive=lambda fig: FakeHtml(fig)),
        )


class FakeHtml(SimpleNamespace):
    """Output of marimo.mpl.interactive."""

    def __init__(self, fig):
        super().__init__(fig=fig)

    def _mime_(self):
        return ("text/html", "interactive")


def test_show_fig_window(monkeypatch):
    """Outside a marimo notebook: the window of the figure."""
    fig = plt.figure()
    shown = []
    monkeypatch.setattr(fig, "show", lambda: shown.append(fig))
    monkeypatch.setitem(sys.modules, "marimo", FakeMarimo(in_notebook=False))
    show_fig(fig)
    assert shown == [fig]
    plt.close(fig)


def test_show_fig_marimo(monkeypatch):
    """In a marimo notebook: the interactive viewer, for the figures ending a cell too."""
    marimo = FakeMarimo(in_notebook=True)
    monkeypatch.setitem(sys.modules, "marimo", marimo)
    monkeypatch.setattr(
        Artist, "_mime_", lambda artist: ("image/png", ""), raising=False
    )
    fig, ax = plt.subplots()
    monkeypatch.setattr(fig, "show", lambda: pytest.fail("no window in marimo"))
    show_fig(fig)
    assert [output.fig for output in marimo.outputs] == [fig]
    assert ax._mime_() == ("text/html", "interactive")  # In place of the static image
    show_fig(fig)  # Set once
    assert len(marimo.outputs) == 2
    plt.close(fig)
