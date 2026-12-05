"""Style of the schematics of the machines, slots and holes."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

P_FONT_SIZE = 12
"""Font size of the names of the points"""
SC_FONT_SIZE = 12
"""Font size of the names of the dimensions"""
TEXT_BOX = dict(  # Parameter of the text box
    boxstyle="round",
    ec=(0.0, 0.0, 0.0),
    fc=(1.0, 1.0, 1.0),
)
"""Box of the texts (matplotlib bbox)"""
# Arrow parameters
ARROW_WIDTH = 2
"""Width of the dimension arrows"""
ARROW_COLOR = "black"
"""Color of the dimension arrows"""
# Schematics lines
SC_LINE_COLOR = "black"
"""Color of the construction lines"""
SC_LINE_STYLE = "dotted"
"""Style of the construction lines"""
SC_LINE_WIDTH = 1
"""Width of the construction lines"""
# Main lines
MAIN_LINE_COLOR = "0.5"
"""Color of the main lines (axes, radii)"""
MAIN_LINE_STYLE = "dotted"
"""Style of the main lines"""
MAIN_LINE_WIDTH = 1
"""Width of the main lines"""


def plot_quote(
    Z1,
    Zlim1,
    Zlim2,
    Z2,
    offset_label: complex = 0,
    fig: Figure | None = None,
    ax: Axes | None = None,
    label=None,
) -> None:
    """Function to plot a "quote" for the scematics."""
    from pyleecan.geometry.segment import Segment

    line1 = Segment(begin=Z1, end=Zlim1)
    line2 = Segment(begin=Zlim1, end=Zlim2)
    line3 = Segment(begin=Zlim2, end=Z2)
    line1.plot(
        fig=fig,
        ax=ax,
        color=SC_LINE_COLOR,
        linestyle=SC_LINE_STYLE,
        linewidth=SC_LINE_WIDTH,
    )
    line2.plot(
        fig=fig,
        ax=ax,
        color=ARROW_COLOR,
        linewidth=ARROW_WIDTH,
        label=label,
        offset_label=offset_label,
        is_arrow=True,
        fontsize=SC_FONT_SIZE,
    )
    line3.plot(
        fig=fig,
        ax=ax,
        color=SC_LINE_COLOR,
        linestyle=SC_LINE_STYLE,
        linewidth=SC_LINE_WIDTH,
    )
