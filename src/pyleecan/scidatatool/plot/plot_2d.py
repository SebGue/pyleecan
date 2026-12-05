"""2D plots of arrays."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.lazy_modules import plt
from pyleecan.scidatatool.plot import COLORS, LINESTYLES
from pyleecan.scidatatool.plot.figure import axis_range, init_fig, show_fig

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


def plot_2D(
    Xdatas: np.ndarray | list,
    Ydatas: list,
    legend_list: list | None = None,
    color_list: list | None = None,
    linestyle_list=None,
    linewidth_list: list | None = None,
    title: str = "",
    xlabel: str = "",
    ylabel: str = "",
    fig: Figure | None = None,
    ax: Axes | None = None,
    is_logscale_x: bool = False,
    is_logscale_y: bool = False,
    is_disp_title: bool = True,
    is_grid: bool = True,
    type_plot: str = "curve",
    fund_harm: float | None = None,
    x_min: float | None = None,
    x_max: float | None = None,
    y_min: float | None = None,
    y_max: float | None = None,
    xticks: list | np.ndarray | None = None,
    xticklabels=None,
    save_path: str | None = None,
    barwidth: float = 5,
    is_show_fig: bool | None = None,
    win_title: str | None = None,
    font_name="arial",
    font_size_title=12,
    font_size_label=10,
    font_size_legend=8,
    is_show_legend: bool = True,
    is_outside_legend: bool = False,
    is_frame_legend: bool | None = None,
    scale_units: str = "x",
    scale: float | None = None,
    width: float = 0.005,
    symbol=".",
    is_indlabels: bool = False,
    annotations=None,
) -> None:
    """Plots a 2D graph (curve, bargraph or barchart) comparing fields in Ydatas.

    Parameters
    ----------
    Xdatas : ndarray
        array of x-axis values
    Ydatas : list
        list of y-axes values
    legend_list : list
        list of legends
    color_list : list
        list of colors to use for each curve
    linestyle_list : list of str, optional
        Styles of the lines
    linewidth_list : list
        list of line width to use for each curve
    title : str
        title of the graph
    xlabel : str
        label for the x-axis
    ylabel : str
        label for the y-axis
    fig : Matplotlib.figure.Figure
        existing figure to use if None create a new one
    ax : Matplotlib.axes.Axes object
        ax on which to plot the data
    is_logscale_x : bool
        boolean indicating if the x-axis must be set in logarithmic scale
    is_logscale_y : bool
        boolean indicating if the y-axis must be set in logarithmic scale
    is_disp_title : bool
        boolean indicating if the title must be displayed
    is_grid : bool
        boolean indicating if the grid must be displayed
    type_plot : str
        type of 2D graph : "curve", "bargraph", "barchart" or "quiver"
    fund_harm : float
        frequency/order/wavenumber of the fundamental harmonic that must be displayed in red in the fft
    x_min : float
        minimum value for the x-axis
    x_max : float
        maximum value for the x-axis
    y_min : float
        minimum value for the y-axis
    y_max : float
        maximum value for the y-axis
    xticks : list
        list of ticks to use for the x-axis
    xticklabels : list of str, optional
        Labels of the ticks of the x axis
    save_path : str
        full path including folder, name and extension of the file to save if save_path is not None
    barwidth : float
        barwidth scaling factor, only if type_plot = "bargraph"
    is_show_fig : bool
        True to show figure after plot
    is_outside_legend : bool
        True to display legend outside the graph
    is_frame_legend : bool
        True to display legend in a frame
    win_title : str
        Title of the plot window
    font_name : str
        Name of the font
    font_size_title : int
        Size of the font of the title
    font_size_label : int
        Size of the font of the labels
    font_size_legend : int
        Size of the font of the legend
    is_show_legend : bool
        True to show the legend
    scale_units : str
        arrow lenght scale factor reference {'width', 'height', 'dots', 'pouces', 'x', 'y', 'xy'}
    scale : float
        arrow lenght factor
    width : float
        arrow width factor
    symbol : str
        Marker of the points
    is_indlabels : bool
        True to write the index of each label instead of the label
    annotations : list of str, optional
        Texts of the points (hidden, shown by the interactive plots)
    """

    # Set is_show_fig if is None
    if linewidth_list is None:
        linewidth_list = [1.5]
    if legend_list is None:
        legend_list = [""]
    if is_show_fig is None:
        is_show_fig = True if fig is None else False

    # Set figure if needed
    if ax is None:
        (fig, ax, _, _) = init_fig(fig=fig, shape="rectangle")
    elif fig is None:
        fig = ax.get_figure(root=True)
    if fig is None:
        raise ValueError("The axes to plot on are not in a figure")

    # Number of curves on a axe
    ndatas = len(Ydatas)

    # Retrocompatibility
    if isinstance(Xdatas, np.ndarray):
        Xdatas = [Xdatas]

    if len(Xdatas) == 1:
        i_Xdatas = [0 for i in range(ndatas)]
    else:
        i_Xdatas = range(ndatas)

    # Expand default arguments
    if color_list is None:
        color_list = COLORS
    if linestyle_list is None:
        linestyle_list = ["solid" for i in range(ndatas)]
    if len(color_list) < ndatas:
        # Repeat colors and change linestyles
        l = len(color_list)
        n = int(np.ceil(ndatas / l))
        color_list = color_list * n
        if len(linestyle_list) < n:
            # Expand linestyles
            linestyle_list = linestyle_list + [
                linestyle for linestyle in LINESTYLES if linestyle not in linestyle_list
            ]
        if len(linestyle_list) < n:
            # Linestyles is still too small -> repeat
            m = int(np.ceil(n / len(linestyle_list)))
            linestyle_list = linestyle_list * m
        linestyles = []
        for i in range(n):
            linestyles += [linestyle_list[i] for j in range(l)]
        linestyle_list = linestyles
    if len(linestyle_list) < ndatas:
        # Repeat linestyles
        m = int(np.ceil(ndatas / len(linestyle_list)))
        linestyle_list = linestyle_list * m
    if len(linewidth_list) < ndatas:
        # Repeat linewidths
        m = int(np.ceil(ndatas / len(linewidth_list)))
        linewidth_list = linewidth_list * m
    if (len(legend_list) == 1 and legend_list[0] == "") or len(legend_list) == 0:
        no_legend = True
        legend_list = ["" for i in range(ndatas)]
    else:
        no_legend = False

    # Plot
    if type_plot == "curve":
        for i in range(ndatas):
            ax.plot(
                Xdatas[i_Xdatas[i]],
                Ydatas[i],
                color=color_list[i],
                label=legend_list[i],
                linewidth=linewidth_list[i],
                ls=linestyle_list[i],
                picker=True,
                pickradius=5,
            )
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            if is_indlabels:
                ax.set_xticklabels(
                    [str(i + 1) for i in range(len(xticklabels))], rotation=0
                )
                ax.annotate(
                    xticklabels, (Xdatas[i_Xdatas[i]], Ydatas[i]), visible=False
                )
            else:
                ax.set_xticklabels(xticklabels, rotation=90)
        if annotations is not None:
            for txt in annotations:
                ax.annotate(
                    txt,
                    (Xdatas[i_Xdatas[i]][0], Ydatas[i][0]),
                    rotation=45,
                    family=font_name,
                    visible=False,
                )
    elif type_plot == "bargraph":
        positions = range(-ndatas + 1, ndatas, 2)
        if x_max is not None:
            width = x_max / barwidth
        else:
            width = Xdatas[i_Xdatas[0]][-1] / barwidth
        for i in range(ndatas):
            # width = (Xdatas[i_Xdatas[i]][1] - Xdatas[i_Xdatas[i]][0]) / ndatas
            barlist = ax.bar(
                Xdatas[i_Xdatas[i]] + positions[i] * width / (2 * ndatas),
                Ydatas[i],
                color=color_list[i],
                width=width,
                label=legend_list[i],
                picker=True,
            )
            if fund_harm is not None:  # Find fundamental
                imax = np.argmin(np.abs(Xdatas[i] - fund_harm))
                if ndatas < 3 and len(color_list) > 2:
                    fund_color = color_list[2]
                else:
                    fund_color = "k"
                barlist[imax].set_edgecolor(fund_color)
                barlist[imax].set_facecolor(fund_color)

        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)

    elif type_plot == "barchart":
        for i in range(ndatas):
            if i == 0:
                ax.bar(
                    range(len(Xdatas[i_Xdatas[i]])),
                    Ydatas[i],
                    color=color_list[i],
                    width=0.5,
                    label=legend_list[i],
                    picker=True,
                )
            else:
                ax.bar(
                    range(len(Xdatas[i_Xdatas[i]])),
                    Ydatas[i],
                    edgecolor=color_list[i],
                    width=0.5,
                    fc="None",
                    lw=1,
                    label=legend_list[i],
                    picker=True,
                )
        plt.xticks(
            range(len(Xdatas[i_Xdatas[i]])),
            [f"{f:.2f}" for f in Xdatas[i_Xdatas[i]]],
            rotation=90,
        )
    elif type_plot == "octave":
        pos = np.arange(0, 1, 1 / (ndatas + 1))[:-1] - (ndatas - 1) / (2 * (ndatas + 1))
        for i in range(ndatas):
            x_axis = np.arange(len(Xdatas[i]))
            ax.bar(
                x_axis + pos[i],
                Ydatas[i],
                edgecolor=color_list[i],
                width=1 / (ndatas + 1),
                # fc="None",
                # lw=1,
                label=legend_list[i],
                picker=True,
            )
        plt.xticks(
            range(len(Xdatas[i_Xdatas[i]])),
            [f"{f:g}" for f in Xdatas[i_Xdatas[i]]],
            rotation=90,
        )
        x_min = -1
        x_max = len(x_axis)
        is_logscale_x = False

    elif type_plot == "quiver":
        for i in range(ndatas):
            x = [e[0] for e in Xdatas[i_Xdatas[i]]]
            y = [e[1] for e in Xdatas[i_Xdatas[i]]]
            ax.quiver(
                x,
                y,
                Ydatas[0][:, 0],
                Ydatas[0][:, 1],
                color=color_list[i],
                scale_units=scale_units,
                scale=scale,
                width=width,
                minshaft=2,
                zorder=10,
                label=legend_list[i],
                headwidth=2,
                headlength=4,
            )

            ax.set_aspect("equal", adjustable="box")

    elif type_plot == "curve_point":
        for i in range(ndatas):
            ax.plot(
                Xdatas[i_Xdatas[i]],
                Ydatas[i],
                color=color_list[i],
                label=legend_list[i],
                linewidth=linewidth_list[i],
                picker=True,
                pickradius=5,
            )
            ax.plot(
                Xdatas[i_Xdatas[i]],
                Ydatas[i],
                symbol,
                markerfacecolor=color_list[i],
                markeredgecolor=color_list[i],
                markersize=10,
            )
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            if is_indlabels:
                ax.set_xticklabels(
                    [str(i + 1) for i in range(len(xticklabels))], rotation=0
                )
                ax.annotate(
                    xticklabels, (Xdatas[i_Xdatas[i]], Ydatas[i]), visible=False
                )
            else:
                ax.set_xticklabels(xticklabels, rotation=90)
    elif type_plot == "point":
        for i in range(ndatas):
            ax.plot(
                Xdatas[i_Xdatas[i]],
                Ydatas[i],
                symbol,
                label=legend_list[i],
                markerfacecolor=color_list[i],
                markeredgecolor=color_list[i],
                markersize=10,
                mew=linewidth_list[i],
                picker=True,
                pickradius=5,
            )
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            if is_indlabels:
                ax.set_xticklabels(
                    [str(i + 1) for i in range(len(xticklabels))], rotation=0
                )
                for j, xdata in enumerate(Xdatas[i_Xdatas[i]]):
                    ax.annotate(xticklabels[j], (xdata, Ydatas[i][j]), visible=False)
            else:
                ax.set_xticklabels(xticklabels, rotation=90)
    elif type_plot == "barStackResultant":
        data = np.asarray(Ydatas[0:-1])

        def get_cumulated_array(data, **kwargs):
            """Bottom of each bar of a stacked plot (clipped values)."""
            cum = data.clip(**kwargs)
            cum = np.cumsum(cum, axis=0)
            d = np.zeros(np.shape(data))
            d[1:] = cum[:-1]
            return d

        cumulated_data = get_cumulated_array(data, min=0)
        cumulated_data_neg = get_cumulated_array(data, max=0)

        # Re-merge negative and positive data.
        row_mask = data < 0
        cumulated_data[row_mask] = cumulated_data_neg[row_mask]
        data_stack = cumulated_data

        for i in range(len(data)):
            ax.bar(
                x=Xdatas[0],
                height=data[i],
                bottom=data_stack[i],
                color=color_list[i],
                label=legend_list[i],
                width=barwidth,
                picker=True,
            )

        ax.bar(
            x=Xdatas[1],
            height=Ydatas[-1],
            width=barwidth,
            color=["k"],
            label="Resultant",
            picker=True,
        )

        ax.legend()

        if xticks is None:
            plt.xticks([])

    elif type_plot == "stack":
        ax.plot(
            Xdatas[i_Xdatas[0]],
            Ydatas[0],
            color=color_list[0],
            label=legend_list[0],
            linewidth=linewidth_list[0],
            ls=linestyle_list[0],
            picker=True,
            pickradius=5,
        )
        if len(Ydatas) > 1:
            stacks = ax.stackplot(
                Xdatas[i_Xdatas[0]],
                Ydatas[1:] * Ydatas[0] / 100,
                colors=color_list[1:],
                labels=legend_list[1:],
            )
            if (
                len(
                    [
                        i
                        for i, n in enumerate(color_list)
                        if n in color_list[i + 1 :] and n not in color_list[:i]
                    ]
                )
                > 0
            ):
                # Add hatches if color_list too small
                hatches = ["", "//", "\\", "+"]
                ncolors = [i for i, n in enumerate(color_list) if n in color_list[:i]][
                    0
                ] - 1
                for ii, stack in enumerate(stacks):
                    stack.set_hatch(hatches[ii // ncolors])
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        ax.yaxis.set_ticks([])
        if xticklabels is not None:
            if is_indlabels:
                ax.set_xticklabels(
                    [str(i + 1) for i in range(len(xticklabels))], rotation=0
                )
                ax.annotate(
                    xticklabels, (Xdatas[i_Xdatas[i]], Ydatas[i]), visible=False
                )
            else:
                ax.set_xticklabels(xticklabels, rotation=90)
        if annotations is not None:
            for txt in annotations:
                ax.annotate(
                    txt,
                    (Xdatas[i_Xdatas[i]][0], Ydatas[i][0]),
                    rotation=45,
                    family=font_name,
                    visible=False,
                )

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    x_min, x_max = axis_range(x_min, x_max)
    y_min, y_max = axis_range(y_min, y_max)
    if x_max is not None:
        ax.set_xlim(right=x_max)
    if x_min is not None:
        ax.set_xlim(left=x_min)

    if y_max is not None:
        ax.set_ylim(top=y_max)
    if y_min is not None:
        ax.set_ylim(bottom=y_min)

    if is_logscale_x:
        ax.set_xscale("log")

    if is_logscale_y:
        ax.set_yscale("log")

    if is_disp_title:
        ax.set_title(title)

    if is_grid:
        ax.grid()

    # Determine if frame is displayed
    if is_frame_legend is None:
        if is_outside_legend:
            is_frame_legend = False
        else:
            is_frame_legend = True

    # if ndatas > 1 and not no_legend:
    if not no_legend:
        if is_outside_legend:
            ax.legend(
                prop={"family": font_name, "size": font_size_legend},
                loc="upper left",
                bbox_to_anchor=(1, 1),
                frameon=is_frame_legend,
            )
        else:
            ax.legend(
                prop={"family": font_name, "size": font_size_legend},
                frameon=is_frame_legend,
            )

    if not is_show_legend:
        legend = ax.get_legend()
        if legend is not None:
            legend.remove()

    # plt.tight_layout()
    for item in (
        [ax.xaxis.label, ax.yaxis.label] + ax.get_xticklabels() + ax.get_yticklabels()
    ):
        item.set_fontname(font_name)
        item.set_fontsize(font_size_label)
    ax.title.set_fontname(font_name)
    ax.title.set_fontsize(font_size_title)

    if save_path is not None:
        save_path = save_path.replace("\\", "/")
        fig.savefig(save_path)
        plt.close()

    if is_show_fig:
        show_fig(fig)

    if win_title:
        manager = plt.get_current_fig_manager()
        if manager is not None:
            manager.set_window_title(win_title)
