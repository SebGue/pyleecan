"""Figures of matplotlib (all the plots of pyleecan)."""

from __future__ import annotations

import io
import pickle
import sys
from collections.abc import Callable
from contextvars import ContextVar
from typing import TYPE_CHECKING, Any

from pyleecan._core.lazy_modules import mpl_patches, plt


if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch


_IN_INTERACTIVE: ContextVar[bool] = ContextVar("_IN_INTERACTIVE", default=False)
"""True while the interactive viewer of marimo renders a figure"""
_MARIMO_STATIC_MIME: list[Callable[[Any], tuple[str, str]]] = []
"""Static renderer of the artists set by marimo, replaced by the interactive one"""


def init_fig(
    fig: Figure | None = None,
    ax: Axes | None = None,
    shape: str = "default",
    is_3d: bool = False,
):
    """Get all the handle and legend of a figure or initialize them
    (for matplotlib).

    Parameters
    ----------
    fig : Matplotlib.figure.Figure
        The figure to get the handle from (can be None)
    ax : Matplotlib.axes.Axes object
        Axis on which to plot the data
    shape : str
        Shape of the figure: "default", "square" or "rectangle" for 20x10 figure
    is_3d : bool
        3D or 2D figure

    Returns
    -------
    (fig,axes,patch_leg,label_leg): Matplotlib.figure.Figure, matplotlib.axes._subplots.AxesSubplot, patch, string
        Figure handle, Axes Handle, List of legend patches, List of legend label

    """
    if fig is None:
        # Create a new figure with empty legend
        if shape == "rectangle":
            if is_3d:
                fig, axes = plt.subplots(
                    tight_layout=True,
                    figsize=(8, 4),
                    subplot_kw=dict(projection="3d"),
                )
            else:
                fig, axes = plt.subplots(tight_layout=True, figsize=(8, 4))
        elif shape == "square":
            if is_3d:
                fig, axes = plt.subplots(
                    tight_layout=True,
                    figsize=(8, 8),
                    subplot_kw=dict(projection="3d"),
                )
            else:
                fig, axes = plt.subplots(tight_layout=True, figsize=(8, 8))
        else:
            if is_3d:
                fig, axes = plt.subplots(
                    tight_layout=True, subplot_kw=dict(projection="3d")
                )
            else:
                fig, axes = plt.subplots(tight_layout=True)
        patch_leg, label_leg = [], []
    else:
        if ax is None:
            axes = fig.axes[0]
        else:
            axes = ax
        if axes.legend_ is None:
            # Empty legend
            patch_leg, label_leg = [], []
        else:
            # Get the symbol and label of all legend entry
            patch_leg = axes.legend_.get_patches()
            label_leg = [t.get_text() for t in axes.legend_.get_texts()]

    return (fig, axes, patch_leg, label_leg)


def copy_fig(fig: Figure):
    """Copy the figure to avoid reference passing.

    Returns
    -------
    Figure
        the new figure object
    """
    # Creating the buffer in which to pickle the fig
    buf = io.BytesIO()
    pickle.dump(fig, buf)
    buf.seek(0)
    # Loading the figure in a new figure
    fig_dock = pickle.load(buf)
    return fig_dock


def add_patch(ax: Axes, patch: Patch) -> None:
    """Add a patch to an axis, as ``ax.add_patch``.

    The limits of a polygon are the ones of its vertices: ``ax.add_patch`` looks for them on
    each edge, most of the time of the plot of a machine.
    """
    if type(patch) is mpl_patches.Polygon and not patch.is_transform_set():
        ax.add_artist(patch)
        ax.update_datalim(patch.get_xy())
        set_in_autoscale: Any = getattr(patch, "_set_in_autoscale", None)
        if set_in_autoscale is not None:  # For ax.relim (recent matplotlib)
            set_in_autoscale(True)
    else:
        ax.add_patch(patch)


def remove_legend(ax: Axes) -> None:
    """Remove the legend of an axis, if there is one."""
    legend = ax.get_legend()
    if legend is not None:
        legend.remove()


def axis_range(low: Any, high: Any) -> tuple[Any, Any]:
    """Limits of an axis, (None, None) when they are equal (one value: range left to matplotlib)."""
    if low is not None and high is not None and low == high:
        return None, None
    return low, high


def set_marimo_interactive() -> None:
    """Figures and axes ending a cell of a marimo notebook shown in its interactive viewer.

    Called by ``show_fig`` and by the import of pyleecan in a marimo notebook; nothing out of one.
    """
    marimo = sys.modules.get("marimo")  # Imported by the notebook, never by pyleecan
    if marimo is None or not marimo.running_in_notebook():
        return
    # In a marimo notebook only; marimo sets its _mime_ (a static image) on the artists when
    # matplotlib is imported, and shows an artist by it
    from matplotlib.artist import Artist

    static = getattr(Artist, "_mime_", None)
    if static is not None and static is not _mime_interactive:
        _MARIMO_STATIC_MIME[:] = [static]
        setattr(Artist, "_mime_", _mime_interactive)  # Not declared by matplotlib


def show_fig(fig: Figure) -> None:
    """Show a figure: in its window, or in the interactive viewer of marimo in a marimo notebook.

    In a marimo notebook the figure is added to the output of the cell, in the viewer of
    ``mo.mpl.interactive`` (pan, zoom, coordinates); a figure, axes or ``(fig, ax)`` ending the cell
    (``machine.plot()``) is shown in it too, in place of the static image of marimo.

    Parameters
    ----------
    fig : Figure
        Figure to show
    """
    marimo = sys.modules.get("marimo")  # Imported by the notebook, never by pyleecan
    if marimo is not None and marimo.running_in_notebook():
        set_marimo_interactive()
        marimo.output.append(_marimo_interactive(fig))
    else:
        fig.show()


def _marimo_interactive(fig: Any) -> Any:
    """Figure in the interactive viewer of marimo (its Html)."""
    token = _IN_INTERACTIVE.set(True)
    try:
        return sys.modules["marimo"].mpl.interactive(fig)
    finally:
        _IN_INTERACTIVE.reset(token)


def _mime_interactive(artist: Any) -> tuple[str, str]:
    """Output of an artist in marimo: its figure in the interactive viewer."""
    if _IN_INTERACTIVE.get():
        # The viewer without server (export) renders the figure by its static _mime_
        return _MARIMO_STATIC_MIME[0](artist)
    return _marimo_interactive(artist.figure)._mime_()
