"""4D plots of arrays (scatter with a size)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from pyleecan._core.lazy_modules import plt
from pyleecan.scidatatool.plot.figure import axis_range, init_fig, show_fig

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


def plot_4D(
    Xdata: np.ndarray,
    Ydata: np.ndarray,
    Zdata: np.ndarray,
    Sdata: np.ndarray | None = None,
    is_same_size: bool = False,
    colormap="jet",
    x_min: float | None = None,
    x_max: float | None = None,
    y_min: float | None = None,
    y_max: float | None = None,
    z_min: float | None = None,
    z_max: float | None = None,
    title: str = "",
    xlabel: str = "",
    ylabel: str = "",
    zlabel: str = "",
    xticks: list | np.ndarray | None = None,
    yticks: list | np.ndarray | None = None,
    xticklabels: list | np.ndarray | None = None,
    yticklabels: list | np.ndarray | None = None,
    annotations: list | np.ndarray | None = None,
    annotation_threshold: float | None = 0.01,
    fig: Figure | None = None,
    ax: Axes | None = None,
    is_logscale_x: bool = False,
    is_logscale_y: bool = False,
    is_logscale_z: bool = False,
    is_disp_title: bool = True,
    type_plot="scatter",
    save_path: str | None = None,
    is_show_fig: bool | None = None,
    is_switch_axes: bool = False,
    win_title: str | None = None,
    font_name="arial",
    font_size_title=12,
    font_size_label=10,
    font_size_legend=8,
    is_grid: bool = False,
    grid_xlw: float | None = None,
    grid_ylw: float | None = None,
    marker_color="k",
    is_hide_annotation: bool = False,
) -> None:
    """Plots a 4D graph.

    Parameters
    ----------
    Xdata : ndarray
        array of x-axis values
    Ydata : ndarray
        array of y-axis values
    Zdata : ndarray
        array of z-axis values
    Sdata : ndarray
        array of 4th axis values
    is_same_size : bool
        in scatter plot, all squares are the same size
    colormap : colormap object
        colormap prescribed by user
    x_min : float
        minimum value for the x-axis (no automated scaling in 3D)
    x_max : float
        maximum value for the x-axis (no automated scaling in 3D)
    y_min : float
        minimum value for the y-axis (no automated scaling in 3D)
    y_max : float
        maximum value for the y-axis (no automated scaling in 3D)
    z_min : float
        minimum value for the z-axis (no automated scaling in 3D)
    z_max : float
        maximum value for the z-axis (no automated scaling in 3D)
    title : str
        title of the graph
    xlabel : str
        label for the x-axis
    ylabel : str
        label for the y-axis
    zlabel : str
        label for the z-axis
    xticks : list
        list of ticks to use for the x-axis
    yticks: list
        list of ticks to use for the y-axis
    xticklabels : list
        list of tick labels to use for the x-axis
    yticklabels : list
        list of tick labels to use for the x-axis
    annotations : list
        list of annotations to apply to data
    annotation_threshold : float
        threshold to plot annotation (percentage of the maximum value)
    fig : Matplotlib.figure.Figure
        existing figure to use if None create a new one
    ax : Matplotlib.axes.Axes object
        ax on which to plot the data
    is_logscale_x : bool
        boolean indicating if the x-axis must be set in logarithmic scale
    is_logscale_y : bool
        boolean indicating if the y-axis must be set in logarithmic scale
    is_logscale_z : bool
        boolean indicating if the z-axis must be set in logarithmic scale
    is_disp_title : bool
        boolean indicating if the title must be displayed
    type_plot : str
        type of 3D graph : "stem", "surf", "pcolor" or "scatter"
    save_path : str
        full path including folder, name and extension of the file to save if save_path is not None
    is_show_fig : bool
        True to show figure after plot
    is_switch_axes : bool
        to switch x and y axes
    win_title : str, optional
        Title of the window
    font_name : str
        Name of the font
    font_size_title : int
        Size of the font of the title
    font_size_label : int
        Size of the font of the labels
    font_size_legend : int
        Size of the font of the legend
    is_grid : bool
        to plot grid
    grid_xlw : float
        grid linewidth along x
    grid_ylw : float
        grid linewidth along y
    marker_color : str
        Color of the markers of a scatter plot
    is_hide_annotation : bool
        True to hide the annotations of a scatter plot
    """

    # Set figure/subplot
    if is_show_fig is None:
        is_show_fig = True if fig is None else False

    # Set if figure is 3D
    if "scatter" not in type_plot:
        is_3d = True
    else:
        is_3d = False

    # Set figure if needed
    if ax is None:
        (fig, ax, _, _) = init_fig(fig=fig, shape="rectangle", is_3d=is_3d)
    elif fig is None:
        fig = ax.get_figure(root=True)
    if fig is None:
        raise ValueError("The axes to plot on are not in a figure")

    # Check logscale on z axis
    if is_logscale_z:
        Zdata = 10 * np.log10(np.abs(Zdata))
        clb_format = "%0.0f"
    else:
        clb_format = "%.4g"

    # Calculate z limits
    if z_max is None:
        z_max = np.nanmax(Zdata)
    if z_min is None:
        if is_logscale_z:
            z_min = 0
        else:
            z_min = z_max / 1e4

    Zdata[Zdata < z_min] = np.nan

    if is_same_size:
        Sdata = np.zeros_like(Zdata)
        Sdata[Zdata > z_max / 1e4] = 30
    elif Sdata is None:
        Sdata = 300 * Zdata / z_max

    # Switch axes
    if is_switch_axes:
        Xdata, Ydata = Ydata, Xdata
        if len(Xdata.shape) > 1:
            Xdata = Xdata.T
        if len(Ydata.shape) > 1:
            Ydata = Ydata.T
        if len(Zdata.shape) > 1:
            Zdata = Zdata.T
        x_min, y_min = y_min, x_min
        x_max, y_max = y_max, x_max
        xlabel, ylabel = ylabel, xlabel
        xticks, yticks = yticks, xticks
        xticklabels, yticklabels = yticklabels, xticklabels
        is_logscale_x, is_logscale_y = is_logscale_y, is_logscale_x

    # Plot
    if type_plot == "scatter":
        c = ax.scatter(
            Xdata,
            Ydata,
            c=Zdata,
            s=Sdata,
            marker="s",
            cmap=colormap,
            vmin=z_min,
            vmax=z_max,
            picker=True,
            pickradius=5,
        )
        clb = fig.colorbar(c, ax=ax, format=clb_format)
        clb.ax.set_title(zlabel, fontsize=font_size_legend, fontname=font_name)
        clb.ax.tick_params(labelsize=font_size_legend)
        for l in clb.ax.yaxis.get_ticklabels():
            l.set_fontfamily(font_name)
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels)
        if annotations is not None:
            for i, txt in enumerate(annotations):
                if Zdata[i] > annotation_threshold and txt is not None:
                    ax.annotate(
                        txt,
                        (Xdata[i], Ydata[i]),
                        rotation=45,
                        family=font_name,
                        visible=not is_hide_annotation,
                    )

    elif type_plot == "scatterX":
        c = ax.scatter(
            Xdata,
            Ydata,
            s=50 * Zdata,
            color=marker_color,
            marker="x",
            picker=True,
            pickradius=5,
        )
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels)

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xlim(*axis_range(x_min, x_max))
    ax.set_ylim(*axis_range(y_min, y_max))

    if is_logscale_x:
        ax.set_xscale("log")

    if is_logscale_y:
        ax.set_yscale("log")

    if is_disp_title:
        ax.set_title(title)

    if is_3d:
        ax3d: Any = ax
        for item in (
            [ax.xaxis.label, ax.yaxis.label, ax3d.zaxis.label]
            + ax.get_xticklabels()
            + ax.get_yticklabels()
            + ax3d.get_zticklabels()
        ):
            item.set_fontsize(font_size_label)
    else:
        for item in (
            [ax.xaxis.label, ax.yaxis.label]
            + ax.get_xticklabels()
            + ax.get_yticklabels()
        ):
            item.set_fontsize(font_size_label)
            item.set_fontname(font_name)
    ax.title.set_fontsize(font_size_title)
    ax.title.set_fontname(font_name)

    if is_grid:
        if grid_xlw is not None:
            ax.xaxis.grid(lw=grid_xlw)
        else:
            ax.xaxis.grid()
        if grid_ylw is not None:
            ax.yaxis.grid(lw=grid_ylw)
        else:
            ax.yaxis.grid()
        # ax.xaxis.grid(False) #To remove grid along x
        # Plot grid below data
        ax.set_axisbelow(True)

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
