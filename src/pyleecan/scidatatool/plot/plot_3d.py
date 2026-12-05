"""3D plots of arrays."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from pyleecan._core.lazy_modules import mpl_art3d, mpl_colors, mpl_image, mplot3d, plt
from pyleecan.scidatatool.plot import COLORS
from pyleecan.scidatatool.plot.figure import axis_range, init_fig, show_fig

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


def plot_3D(
    Xdata: np.ndarray,
    Ydata: np.ndarray,
    Zdata: np.ndarray,
    colormap="jet",
    color_list=None,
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
    yticks=None,
    xticklabels=None,
    yticklabels=None,
    fig: Figure | None = None,
    ax: Axes | None = None,
    is_logscale_x: bool = False,
    is_logscale_y: bool = False,
    is_logscale_z: bool = False,
    is_disp_title: bool = True,
    type_plot: str = "stem",
    is_contour: bool = False,
    is_shading_flat: bool = False,
    save_path: str | None = None,
    is_show_fig: bool | None = None,
    is_switch_axes: bool = False,
    win_title: str | None = None,
    font_name="arial",
    font_size_title=12,
    font_size_label=10,
    font_size_legend=8,
    levels: list[float | int] | None = None,
    gamma: int | float = 1,
    n_ticks: int = 7,
) -> None:
    """Plots a 3D graph ("stem", "surf" or "pcolor").

    Parameters
    ----------
    Xdata : ndarray
        array of x-axis values
    Ydata : ndarray
        array of y-axis values
    Zdata : ndarray
        array of z-axis values
    colormap : colormap object
        colormap prescribed by user
    color_list : list, optional
        Colors of the components (None: default ones)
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
    yticks : list, optional
        Ticks of the y axis
    xticklabels : list of str, optional
        Labels of the ticks of the x axis
    yticklabels : list of str, optional
        Labels of the ticks of the y axis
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
        type of 3D graph : "stem", "surf", "pcolor", "pcolormesh" or "scatter"
    is_contour : bool
        True to show contour line if type_plot = "pcolor" or "pcolormesh"
    is_shading_flat : bool
        True to use flat shading instead of Gouraud for pcolormesh or bilinear for pcolor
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
    levels : list of float or int
        the levels for the contour to be drawn if is_contour is True and type_plot is "pcolormesh"
        if None, the levels will be determined automatically
    gamma : int or float
        the power of the PowerNorm that can be used if type_plot is "pcolormesh"
    n_ticks : int
        the number of ticks that will be displayed on the colorbar if type_plot is "pcolormesh" and
        gamma != 1
    """

    # Set if figure must be shown if is_show_fig is None
    if is_show_fig is None:
        is_show_fig = True if fig is None else False

    # Set if figure is 3D
    if type_plot not in ["pcolor", "pcolormesh", "scatter", "scatterX"]:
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

    if color_list is None:
        color_list = COLORS

    # Calculate z limits
    if z_min is None:
        z_min = np.nanmin(Zdata)
    if z_max is None:
        z_max = np.nanmax(Zdata)

    # Check logscale on z axis
    if is_logscale_z:
        Zdata = 10 * np.log10(np.abs(Zdata))
        clb_format = "%0.0f"
    else:
        clb_format = "%.4g"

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
        is_logscale_x, is_logscale_y = is_logscale_y, is_logscale_x

    # Axes whose members depend on the projection
    ax3d: Any = ax

    # Plot
    if type_plot == "stem":
        if not isinstance(ax, mplot3d.Axes3D):
            raise TypeError("3D plots need 3D axes (projection=3d)")
        cmap = plt.get_cmap(colormap)
        for xi, yi, zi in zip(Xdata, Ydata, Zdata, strict=True):
            line = mpl_art3d.Line3D(
                *zip((xi, yi, 0), (xi, yi, zi), strict=True),
                linewidth=2.0,
                marker="o",
                markersize=3.0,
                markevery=(1, 1),
                color=cmap(0),
            )
            ax.add_line(line)
        ax.set_xlim3d(*axis_range(x_max, x_min))
        ax.set_ylim3d(*axis_range(y_min, y_max))
        ax.set_zlim3d(*axis_range(z_min, z_max))
        # set correct angle
        ax.view_init(elev=20.0, azim=45)
        ax.zaxis.set_rotate_label(False)
        ax.set_zlabel(zlabel, rotation=0)
        ax.xaxis.labelpad = 5
        ax.yaxis.labelpad = 5
        ax.zaxis.labelpad = 5
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels, rotation=90)
        # white background
        ax3d.xaxis.pane.fill = False
        ax3d.yaxis.pane.fill = False
        ax3d.zaxis.pane.fill = False
        ax3d.xaxis.pane.set_edgecolor("w")
        ax3d.yaxis.pane.set_edgecolor("w")
        ax3d.zaxis.pane.set_edgecolor("w")
    elif type_plot == "surf":
        if not isinstance(ax, mplot3d.Axes3D):
            raise TypeError("3D plots need 3D axes (projection=3d)")
        ax.plot_surface(Xdata, Ydata, Zdata, cmap=colormap)
        ax.set_xlim3d(*axis_range(x_max, x_min))
        ax.set_ylim3d(*axis_range(y_min, y_max))
        ax.set_zlim3d(*axis_range(z_min, z_max))
        ax.zaxis.set_rotate_label(False)
        ax.set_zlabel(zlabel, rotation=0)
        ax.xaxis.labelpad = 5
        ax.yaxis.labelpad = 5
        ax.zaxis.labelpad = 5
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels, rotation=90)
        # white background
        ax3d.xaxis.pane.fill = False
        ax3d.yaxis.pane.fill = False
        ax3d.zaxis.pane.fill = False
        ax3d.xaxis.pane.set_edgecolor("w")
        ax3d.yaxis.pane.set_edgecolor("w")
        ax3d.zaxis.pane.set_edgecolor("w")
    elif type_plot == "pcolor":
        if is_shading_flat:
            interpolation: Any = None
        else:
            interpolation = "bilinear"
        Zdata[Zdata < z_min] = z_min
        Zdata[Zdata > z_max] = z_max
        # Handle descending order axes (e.g. spectrogram of run-down in freq/rpm map)
        if Ydata[-1] < Ydata[0]:
            Ydata = Ydata[::-1]
            Zdata = Zdata[:, ::-1]
        if Xdata[-1] < Xdata[0]:
            Xdata = Xdata[::-1]
            Zdata = Zdata[::-1, :]
        im = mpl_image.NonUniformImage(
            ax,
            interpolation=interpolation,
            extent=(x_min, x_max, y_max, y_min),
            cmap=colormap,
            picker=10,
        )
        # if Zdata.shape[0] == Xdata.size:
        #     im.set_data(Xdata, Ydata, Zdata.T)
        # else:
        #     # Enabling transposition
        im.set_data(Xdata, Ydata, Zdata)
        im.set_clim(z_min, z_max)
        ax.add_image(im)
        if is_contour:
            # if Zdata.shape[0] == Xdata.size:
            #     ax.contour(Xdata, Ydata, Zdata.T, colors="black", linewidths=0.8)
            # else:
            #     # Enabling transposition
            ax.contour(Xdata, Ydata, Zdata, colors="black", linewidths=0.8)
        clb = fig.colorbar(im, ax=ax, format=clb_format)
        clb.ax.set_title(zlabel, fontsize=font_size_legend, fontname=font_name)
        clb.ax.tick_params(labelsize=font_size_legend)
        for l in clb.ax.yaxis.get_ticklabels():
            l.set_fontfamily(font_name)
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels, rotation=90)
        ax.set_xlim(*axis_range(x_min, x_max))
        ax.set_ylim(*axis_range(y_min, y_max))
    elif type_plot == "pcolormesh":
        if is_shading_flat:
            shading = "flat"
        else:
            shading = "gouraud"
        if gamma == 1:
            c = ax.pcolormesh(
                Xdata,
                Ydata,
                Zdata,
                cmap=colormap,
                shading=shading,
                antialiased=True,
                picker=True,
                vmin=z_min,
                vmax=z_max,
            )
            clb = fig.colorbar(c, ax=ax)
        else:
            c = ax.pcolormesh(
                Xdata,
                Ydata,
                Zdata,
                cmap=colormap,
                shading=shading,
                antialiased=True,
                picker=True,
                norm=mpl_colors.PowerNorm(vmin=z_min, vmax=z_max, gamma=gamma),
            )
            # Number of ticks on the colorbar
            N = n_ticks
            ticks = [
                z_min + i ** (1 / gamma) * (z_max - z_min) / (N - 1) ** (1 / gamma)
                for i in range(N)
            ]
            clb = fig.colorbar(c, ax=ax, ticks=ticks)
        clb.ax.set_title(zlabel, fontsize=font_size_legend, fontname=font_name)
        clb.ax.tick_params(labelsize=font_size_legend)
        if is_contour:
            if levels is None:
                CS = ax.contour(Xdata, Ydata, Zdata, colors="black", linewidths=0.8)
            else:
                CS = ax.contour(
                    Xdata, Ydata, Zdata, colors="black", linewidths=0.8, levels=levels
                )
            ax.clabel(
                CS,
                np.asarray(CS.levels),
                inline=True,
                fmt="%4g",
                fontsize=font_size_legend,
            )
        for l in clb.ax.yaxis.get_ticklabels():
            l.set_fontfamily(font_name)
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels, rotation=90)
        ax.set_xlim(*axis_range(x_min, x_max))
        ax.set_ylim(*axis_range(y_min, y_max))
    elif type_plot == "scatter":
        c = ax.scatter(
            Xdata,
            Ydata,
            # s=10,
            c=Zdata,
            marker=".",
            cmap=colormap,
            vmin=z_min,
            vmax=z_max,
            picker=True,
            pickradius=5,
        )
        clb = fig.colorbar(c, ax=ax)
        clb.ax.set_title(zlabel, fontsize=font_size_legend, fontname=font_name)
        clb.ax.tick_params(labelsize=font_size_legend)
        for l in clb.ax.yaxis.get_ticklabels():
            l.set_fontfamily(font_name)
        if xticks is not None:
            ax.xaxis.set_ticks(xticks)
            plt.xticks(rotation=90, ha="center", va="top")
        if yticks is not None:
            ax.yaxis.set_ticks(yticks)
        if xticklabels is not None:
            ax.set_xticklabels(xticklabels, rotation=90)
        if yticklabels is not None:
            ax.set_yticklabels(yticklabels, rotation=90)

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    if is_logscale_x:
        ax.set_xscale("log")

    if is_logscale_y:
        ax.set_yscale("log")

    if is_disp_title:
        ax.set_title(title)

    if is_3d:
        if not isinstance(ax, mplot3d.Axes3D):
            raise TypeError("3D plots need 3D axes (projection=3d)")
        for item in (
            [ax.xaxis.label, ax.yaxis.label, ax.zaxis.label]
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
