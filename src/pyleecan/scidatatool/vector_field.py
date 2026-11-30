    from numpy import array, array2string, column_stack, exp, real, squeeze

    from ....Functions.Load.import_class import import_class
    from ....Functions.SciDataTool.conversions import (
        rphiz_to_xyz,
        rphiz_to_xyz_field,
        xyz_to_rphiz,
    )
    from ....Functions.SciDataTool.Plot import REV_COMP_DICT
    from ....Functions.SciDataTool.Plot.plot_2D import plot_2D


    def plot_2D_Data(
        self,
        *arg_list,
        axis_data=None,
        radius=None,
        is_norm=False,
        unit="SI",
        component_list=None,
        data_list=[],
        legend_list=[],
        color_list=None,
        linestyles=None,
        linewidth_list=[1.5],
        save_path=None,
        x_min=None,
        x_max=None,
        y_min=None,
        y_max=None,
        is_logscale_x=False,
        is_logscale_y=False,
        is_disp_title=True,
        is_grid=True,
        is_auto_ticks=True,
        is_auto_range=False,
        fig=None,
        ax=None,
        barwidth=100,
        type_plot=None,
        fund_harm_dict=None,
        is_show_fig=None,
        win_title=None,
        thresh=None,
        font_name="arial",
        font_size_title=12,
        font_size_label=10,
        font_size_legend=8,
        scale_units="x",
        scale=None,
        width=0.005,
        phase=0,
        is_show_legend=True,
        is_outside_legend=False,
        is_frame_legend=True,
    ):
        """Plots a field as a function of time

        Parameters
        ----------
        self : Output
            an Output object
        Data_str : str
            name of the Data Object to plot (e.g. "mag.Br")
        *arg_list : list of str
            arguments to specify which axes to plot
        radius : float
            radius used for quiver plot
        is_norm : bool
            boolean indicating if the field must be normalized
        unit : str
            unit in which to plot the field
        data_list : list
            list of Data objects to compare
        component_list : list
            list of component names to plot in separate figures
        legend_list : list
            list of legends to use for each Data object (including reference one) instead of data.name
        color_list : list
            list of colors to use for each Data object
        save_path : str
            full path of the png file where the figure is saved if save_path is not None
        x_min : float
            minimum value for the x-axis
        x_max : float
            maximum value for the x-axis
        y_min : float
            minimum value for the y-axis
        y_max : float
            maximum value for the y-axis
        is_logscale_x : bool
            boolean indicating if the x-axis must be set in logarithmic scale
        is_logscale_y : bool
            boolean indicating if the y-axis must be set in logarithmic scale
        is_disp_title : bool
            boolean indicating if the title must be displayed
        is_grid : bool
            boolean indicating if the grid must be displayed
        is_auto_ticks : bool
            in fft, adjust ticks to freqs (deactivate if too close)
        is_auto_range : bool
            in fft, display up to 1% of max
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            ax on which to plot the data
        barwidth : float
            barwidth scaling factor, only if type_plot = "bargraph"
        type_plot : str
            type of 2D graph : "curve", "bargraph", "barchart" or "quiver"
        fund_harm_dict : dict
            Dict containing axis name as key and frequency/order/wavenumber of fundamental harmonic as value to display fundamental harmonic in red in the fft
        is_show_fig : bool
            True to show figure after plot
        thresh : float
            threshold for automatic fft ticks
        scale_units : str
            arrow lenght scale factor reference {'width', 'height', 'dots', 'pouces', 'x', 'y', 'xy'}
        scale : float
            arrow length factor
        width : float
            arrow width factor
        is_outside_legend : bool
            True to display legend outside the graph
        is_frame_legend : bool
            True to display legend in a frame
        """

        # Dynamic import to avoid import loop
        DataPattern = import_class("pyleecan.Classes", "DataPattern")

        # Special case of quiver plot
        if type_plot == "quiver":
            if component_list is None:
                title = "Total " + self.name
                result = self.get_xyz_along(
                    arg_list,
                    axis_data=axis_data,
                    unit=unit,
                    is_norm=is_norm,
                )

                if "x" in result and "y" in result:
                    Xdatas = column_stack((result["x"], result["y"]))
                else:
                    if radius is None:
                        radius = 1
                    phi = result["angle"]
                    rphi = column_stack((array([radius] * len(phi)), phi))
                    Xdatas = rphiz_to_xyz(rphi)

                Ydatas = column_stack(
                    (squeeze(result["comp_x"]), squeeze(result["comp_y"]))
                )
            else:
                title = REV_COMP_DICT[component_list[0]].capitalize() + " " + self.name
                if component_list[0] in ["comp_x", "comp_y"]:
                    vecfield = self.to_xyz()
                    result = vecfield.components[component_list[0]].get_along(
                        arg_list,
                        axis_data=axis_data,
                        unit=unit,
                        is_norm=is_norm,
                    )
                    if "x" in result and "y" in result:
                        Xdatas = column_stack((result["x"], result["y"]))
                    else:
                        if radius is None:
                            radius = 1
                        phi = result["angle"]
                        rphi = column_stack((array([radius] * len(phi)), phi))
                        Xdatas = rphiz_to_xyz(rphi)
                    Y_comp = result[vecfield.components[component_list[0]].symbol]
                    if component_list[0] == "comp_x":
                        Y_comp[Xdatas[:, 0] < 0] = -Y_comp[Xdatas[:, 0] < 0]
                        Ydatas = column_stack((Y_comp, 0 * Y_comp, 0 * Y_comp))
                    else:
                        Y_comp[Xdatas[:, 1] < 0] = -Y_comp[Xdatas[:, 1] < 0]
                        Ydatas = column_stack((0 * Y_comp, Y_comp, 0 * Y_comp))
                else:
                    vecfield = self.to_rphiz()
                    result = vecfield.components[component_list[0]].get_along(
                        arg_list,
                        axis_data=axis_data,
                        unit=unit,
                        is_norm=is_norm,
                    )
                    Y_comp = result[vecfield.components[component_list[0]].symbol]

                    if "x" in result and "y" in result:
                        Xdatas = column_stack((result["x"], result["y"]))
                        rphiz = xyz_to_rphiz(Xdatas)

                        if component_list[0] == "radial":
                            Y_3d = column_stack((Y_comp, 0 * Y_comp, 0 * Y_comp))
                        else:
                            Y_3d = column_stack((0 * Y_comp, Y_comp, 0 * Y_comp))

                        Ydatas = rphiz_to_xyz_field(Y_3d, rphiz[:, 1])

                    else:
                        if radius is None:
                            radius = 1
                        phi = result["angle"]
                        rphi = column_stack((array([radius] * len(phi)), phi))
                        Xdatas = rphiz_to_xyz(rphi)
                        if component_list[0] == "radial":
                            Y_3d = column_stack((Y_comp, 0 * Y_comp, 0 * Y_comp))
                        else:
                            Y_3d = column_stack((0 * Y_comp, Y_comp, 0 * Y_comp))

                        Ydatas = rphiz_to_xyz_field(Y_3d, phi)

            Ydatas = real(Ydatas * exp(1j * phase))

            title2 = " for "
            if "time" in result:
                if isinstance(result["time"], str):
                    time_str = result["time"]
                else:
                    time_str = array2string(
                        result["time"], formatter={"float_kind": "{:.3g}".format}
                    )
                title2 += (
                    "time="
                    + time_str.replace(" ", ", ").replace("[", "").replace("]", "")
                    + "[s]"
                )
            elif "freqs" in result:
                title2 += (
                    "freqs="
                    + array2string(
                        result["freqs"], formatter={"float_kind": "{:.5g}".format}
                    )
                    .replace(" ", ", ")
                    .replace("[", "")
                    .replace("]", "")
                    + "[Hz]"
                )

            title3 = ""
            axes_dict_other = result["axes_dict_other"]
            for axis_name in axes_dict_other:
                is_display = True
                for axis in self.get_axes():
                    if axis.name == axis_name:
                        if isinstance(axis, DataPattern) and len(axis.unique_indices) == 1:
                            is_display = False
                if is_display:
                    if isinstance(axes_dict_other[axis_name][0], str):
                        title3 += axis_name + "=" + axes_dict_other[axis_name][0]
                    else:
                        title3 += (
                            axis_name
                            + "="
                            + array2string(
                                axes_dict_other[axis_name][0],
                                formatter={"float_kind": "{:.3g}".format},
                            )
                            .replace(" ", ", ")
                            .replace("[", "")
                            .replace("]", "")
                            + " ["
                            + axes_dict_other[axis_name][1]
                            + "], "
                        )
            if title2 == " for " and title3 == "":
                title2 = ""
            title = title + title2 + title3

            # Normalize Ydatas
            # Ydatas = Ydatas / (np_max(Ydatas) * 0.001 * radius)
            plot_2D(
                [Xdatas],
                [Ydatas],
                color_list=color_list,
                linestyle_list=linestyles,
                linewidth_list=linewidth_list,
                title=title,
                legend_list=[self.name],
                xlabel="[m]",
                ylabel="[m]",
                fig=fig,
                ax=ax,
                type_plot="quiver",
                save_path=save_path,
                is_show_fig=is_show_fig,
                win_title=win_title,
                font_name=font_name,
                font_size_title=font_size_title,
                font_size_label=font_size_label,
                font_size_legend=font_size_legend,
                is_show_legend=is_show_legend,
                is_grid=False,
                scale_units=scale_units,
                scale=scale,
                width=width,
                is_outside_legend=is_outside_legend,
                is_frame_legend=is_frame_legend,
            )

        else:
            # Call the plot on each component
            if component_list is None:  # default: extract all components
                component_list = self.components.keys()
            for i, comp in enumerate(component_list):
                # (fig, axes, patch_leg, label_leg) = init_fig(None, shape="rectangle")

                if save_path is not None and len(component_list) > 1:
                    save_path_comp = (
                        save_path.split(".")[0] + "_" + comp + "." + save_path.split(".")[1]
                    )
                else:
                    save_path_comp = save_path

                self.components[comp].plot_2D_Data(
                    arg_list,
                    axis_data=axis_data,
                    is_norm=is_norm,
                    unit=unit,
                    data_list=[dat.components[comp] for dat in data_list],
                    legend_list=legend_list,
                    linestyles=linestyles,
                    color_list=color_list,
                    save_path=save_path_comp,
                    x_min=x_min,
                    x_max=x_max,
                    y_min=y_min,
                    y_max=y_max,
                    is_logscale_x=is_logscale_x,
                    is_logscale_y=is_logscale_y,
                    is_disp_title=is_disp_title,
                    is_grid=is_grid,
                    is_auto_ticks=is_auto_ticks,
                    is_auto_range=is_auto_range,
                    fig=fig,
                    ax=ax,
                    barwidth=barwidth,
                    type_plot=type_plot,
                    fund_harm_dict=fund_harm_dict,
                    is_show_fig=is_show_fig,
                    thresh=thresh,
                    font_name=font_name,
                    font_size_title=font_size_title,
                    font_size_label=font_size_label,
                    font_size_legend=font_size_legend,
                    is_show_legend=is_show_legend,
                    is_outside_legend=is_outside_legend,
                    is_frame_legend=is_frame_legend,
                )
    from copy import copy

    import imageio
    import matplotlib.pyplot as plt
    import numpy as np

    from ....Functions.SciDataTool.Plot.init_fig import copy_fig, init_fig


    def plot_2D_Data_Animated(
        self,
        animated_axis,
        *arg_list,
        nb_frames=50,
        fps=10,
        axis_data=None,
        radius=None,
        is_norm=False,
        unit="SI",
        component_list=None,
        data_list=[],
        legend_list=[],
        color_list=None,
        linestyles=None,
        linewidth_list=[1.5],
        save_path=None,
        x_min=None,
        x_max=None,
        y_min=None,
        y_max=None,
        is_logscale_x=False,
        is_logscale_y=False,
        is_disp_title=True,
        is_grid=True,
        is_auto_ticks=True,
        is_auto_range=False,
        fig=None,
        ax=None,
        barwidth=100,
        type_plot=None,
        fund_harm_dict=None,
        is_show_fig=None,
        win_title=None,
        thresh=0.02,
        font_name="arial",
        font_size_title=12,
        font_size_label=10,
        font_size_legend=8,
        scale_units="x",
        scale=None,
        width=0.005,
        phase=0,
        is_show_legend=True,
        is_outside_legend=False,
        is_frame_legend=True,
        is_plot_only=False,
    ):
        """Plots a field as a function of time

        Parameters
        ----------
        self : VectorField
            an VectorField object
        Data_str : str
            name of the Data Object to plot (e.g. "mag.Br")
        animated_axis : str
            The field will be animated along this axis
        *arg_list : list of str
            arguments to specify which axes to plot
        nb_frames : int
            number of frames used to build the gif
        fps: int
            frames displayed per second
        radius : float
            radius used for quiver plot
        is_norm : bool
            boolean indicating if the field must be normalized
        unit : str
            unit in which to plot the field
        data_list : list
            list of Data objects to compare
        component_list : list
            list of component names to plot in separate figures
        legend_list : list
            list of legends to use for each Data object (including reference one) instead of data.name
        color_list : list
            list of colors to use for each Data object
        save_path : str
            full path of the png file where the figure is saved if save_path is not None
        x_min : float
            minimum value for the x-axis
        x_max : float
            maximum value for the x-axis
        y_min : float
            minimum value for the y-axis
        y_max : float
            maximum value for the y-axis
        is_logscale_x : bool
            boolean indicating if the x-axis must be set in logarithmic scale
        is_logscale_y : bool
            boolean indicating if the y-axis must be set in logarithmic scale
        is_disp_title : bool
            boolean indicating if the title must be displayed
        is_grid : bool
            boolean indicating if the grid must be displayed
        is_auto_ticks : bool
            in fft, adjust ticks to freqs (deactivate if too close)
        is_auto_range : bool
            in fft, display up to 1% of max
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            ax on which to plot the data
        barwidth : float
            barwidth scaling factor, only if type_plot = "bargraph"
        type_plot : str
            type of 2D graph : "curve", "bargraph", "barchart" or "quiver"
        fund_harm_dict : dict
            Dict containing axis name as key and frequency/order/wavenumber of fundamental harmonic as value to display fundamental harmonic in red in the fft
        is_show_fig : bool
            True to show figure after plot
        thresh : float
            threshold for automatic fft ticks
        scale : float
            arrow length factor in quiver. Be careful, if scale = None then there will be a normalization on the arrows on each frame
        width : float
            arrow width factor in quiver
        is_plot_only : bool
            True to remove axes, title and legend
        """

        # Special case of quiver plot
        if type_plot == "quiver":
            # list of png to make the gif
            images = list()

            # definition of the step along animated axis
            result = self.get_rphiz_along(animated_axis)
            animated_axis_name = animated_axis.split("[")[0]
            animated_values = result[animated_axis_name]
            value_max = np.nanmax(animated_values)
            value_min = np.nanmin(animated_values)
            variation_step = (value_max - value_min) / nb_frames

            # Getting the name of the gif
            save_path_gif = save_path.replace(".png", ".gif")
            fig.suptitle(None)
            # Copy_fig make a deep copy so that the machine plot is conserved
            deepcopy_fig = copy_fig(fig)

            # Params settings
            save_path = None
            is_show_fig = False

            # for value in animated_values:
            while value_min < value_max - variation_step:
                # Select a frequency and make it rotate by playing on the phase
                if "freqs" in arg_list[0]:
                    arg_list0 = arg_list
                    step = (value_min / variation_step) / nb_frames
                    phase = 2 * np.pi * step

                # or directly select an instant/element in the animated axis
                else:
                    if animated_axis_name in arg_list:
                        arg_listx = list(arg_list)
                        ind_ax = arg_listx.index(animated_axis_name)
                        arg_listx.pop(ind_ax)
                        arg_list0 = (animated_axis_name + "=" + str(value_min),) + tuple(
                            arg_listx
                        )
                        phase = 0
                    else:
                        arg_list0 = (animated_axis_name + "=" + str(value_min),) + arg_list
                        phase = 0

                # Call to plot_2D_Data of VectorField class, which manage the quiver case
                self.plot_2D_Data(
                    *arg_list0,
                    axis_data=axis_data,
                    radius=radius,
                    is_norm=is_norm,
                    unit=unit,
                    component_list=component_list,
                    data_list=data_list,
                    legend_list=legend_list,
                    color_list=color_list,
                    linestyles=linestyles,
                    linewidth_list=linewidth_list,
                    save_path=save_path,
                    x_min=x_min,
                    x_max=x_max,
                    y_min=y_min,
                    y_max=y_max,
                    is_logscale_x=is_logscale_x,
                    is_logscale_y=is_logscale_y,
                    is_disp_title=False,
                    is_grid=is_grid,
                    is_auto_ticks=is_auto_ticks,
                    is_auto_range=is_auto_range,
                    fig=fig,
                    ax=ax,
                    barwidth=barwidth,
                    type_plot=type_plot,
                    fund_harm_dict=fund_harm_dict,
                    is_show_fig=is_show_fig,
                    win_title=win_title,
                    thresh=thresh,
                    font_name=font_name,
                    font_size_title=font_size_title,
                    font_size_label=font_size_label,
                    font_size_legend=font_size_legend,
                    scale=scale,
                    width=width,
                    phase=phase,
                    scale_units=scale_units,
                    is_show_legend=is_show_legend,
                    is_outside_legend=is_outside_legend,
                    is_frame_legend=is_frame_legend,
                )

                if is_plot_only:
                    ax.set_axis_off()
                    ax.set_title("")
                    ax.get_legend().remove()

                fig.canvas.draw()
                image = np.frombuffer(fig.canvas.tostring_rgb(), dtype="uint8")
                image = image.reshape(fig.canvas.get_width_height()[::-1] + (3,))
                images.append(image)

                # Fig and ax reset to default for background
                fig, ax, _, _ = init_fig()
                deepcopy_ax = deepcopy_fig.axes[0]
                for patch in deepcopy_ax.patches:
                    patch_cpy = copy(patch)
                    patch_cpy.axes = None
                    patch_cpy.figure = None
                    patch_cpy.set_transform(ax.transData)
                    ax.add_patch(patch_cpy)
                ax.set_xlim(deepcopy_ax.get_xlim())
                ax.set_ylim(deepcopy_ax.get_ylim())
                ax.set_xlabel(deepcopy_ax.get_xlabel())
                ax.set_ylabel(deepcopy_ax.get_ylabel())
                ax.set_title(deepcopy_ax.get_title())
                fig.suptitle(None)
                # While condition incrementation
                value_min += variation_step

            # Creating the gif
            plt.close(fig)
            imageio.mimsave(save_path_gif, images, format="GIF-PIL", fps=fps)

        else:
            # Call the plot on each component
            if component_list is None:  # default: extract all components
                component_list = self.components.keys()
            for i, comp in enumerate(component_list):
                # (fig, axes, patch_leg, label_leg) = init_fig(None, shape="rectangle")

                if save_path is not None and len(component_list) > 1:
                    save_path_comp = (
                        save_path.split(".")[0] + "_" + comp + "." + save_path.split(".")[1]
                    )
                else:
                    save_path_comp = save_path

                self.components[comp].plot_2D_Data_Animated(
                    animated_axis,
                    *arg_list,
                    nb_frames=nb_frames,
                    fps=fps,
                    axis_data=axis_data,
                    is_norm=is_norm,
                    unit=unit,
                    data_list=[dat.components[comp] for dat in data_list],
                    legend_list=legend_list,
                    color_list=color_list,
                    save_path=save_path_comp,
                    x_min=x_min,
                    x_max=x_max,
                    y_min=y_min,
                    y_max=y_max,
                    is_logscale_x=is_logscale_x,
                    is_logscale_y=is_logscale_y,
                    is_disp_title=is_disp_title,
                    is_grid=is_grid,
                    is_auto_ticks=is_auto_ticks,
                    is_auto_range=is_auto_range,
                    fig=fig,
                    ax=ax,
                    barwidth=barwidth,
                    type_plot=type_plot,
                    fund_harm_dict=fund_harm_dict,
                    is_show_fig=is_show_fig,
                    thresh=thresh,
                    font_name=font_name,
                    font_size_title=font_size_title,
                    font_size_label=font_size_label,
                    font_size_legend=font_size_legend,
                )
    def plot_3D_Data(
        self,
        *arg_list,
        axis_data=None,
        is_norm=False,
        unit="SI",
        component_list=None,
        save_path=None,
        x_min=None,
        x_max=None,
        y_min=None,
        y_max=None,
        z_min=None,
        z_max=None,
        z_range=None,
        is_auto_ticks=True,
        is_auto_range=False,
        is_2D_view=True,
        is_same_size=False,
        N_stem=100,
        fig=None,
        ax=None,
        is_show_fig=None,
        is_logscale_x=False,
        is_logscale_y=False,
        is_logscale_z=False,
        thresh=None,
        is_switch_axes=False,
        colormap="jet",
        win_title=None,
        font_name="arial",
        font_size_title=12,
        font_size_label=10,
        font_size_legend=8,
    ):
        """Plots a field as a function of time

        Parameters
        ----------
        self : Output
            an Output object
        Data_str : str
            name of the Data Object to plot (e.g. "mag.Br")
        *arg_list : list of str
            arguments to specify which axes to plot
        is_norm : bool
            boolean indicating if the field must be normalized
        unit : str
            unit in which to plot the field
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        x_min : float
            minimum value for the x-axis
        x_max : float
            maximum value for the x-axis
        y_min : float
            minimum value for the y-axis
        y_max : float
            maximum value for the y-axis
        z_min : float
            minimum value for the z-axis
        z_max : float
            maximum value for the z-axis
        is_auto_ticks : bool
            in fft, adjust ticks to freqs (deactivate if too close)
        is_auto_range : bool
            in fft, display up to 1% of max
        is_2D_view : bool
            True to plot Data in xy plane and put z as colormap
        is_same_size : bool
            True to have all color blocks with same size in 2D view
        N_stem : int
            number of harmonics to plot (only for stem plots)
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            ax on which to plot the data
        is_show_fig : bool
            True to show figure after plot
        is_logscale_x : bool
            boolean indicating if the x-axis must be set in logarithmic scale
        is_logscale_y : bool
            boolean indicating if the y-axis must be set in logarithmic scale
        is_logscale_z : bool
            boolean indicating if the z-axis must be set in logarithmic scale
        thresh : float
            threshold for automatic fft ticks
        is_switch_axes : bool
            to switch x and y axes
        """

        # Call the plot on each component
        if component_list is None:  # default: extract all components
            component_list = self.components.keys()
        for i, comp in enumerate(component_list):

            if save_path is not None and len(component_list) > 1:
                save_path_comp = (
                    save_path.split(".")[0] + "_" + comp + "." + save_path.split(".")[1]
                )
            else:
                save_path_comp = save_path

            self.components[comp].plot_3D_Data(
                arg_list,
                axis_data=axis_data,
                is_norm=is_norm,
                unit=unit,
                save_path=save_path_comp,
                x_min=x_min,
                x_max=x_max,
                y_min=y_min,
                y_max=y_max,
                z_min=z_min,
                z_max=z_max,
                colormap=colormap,
                is_auto_ticks=is_auto_ticks,
                is_auto_range=is_auto_range,
                is_2D_view=is_2D_view,
                is_same_size=is_same_size,
                N_stem=N_stem,
                fig=fig,
                ax=ax,
                is_show_fig=is_show_fig,
                is_logscale_x=is_logscale_x,
                is_logscale_y=is_logscale_y,
                is_logscale_z=is_logscale_z,
                thresh=thresh,
                is_switch_axes=is_switch_axes,
                win_title=win_title,
                font_name=font_name,
                font_size_title=font_size_title,
                font_size_label=font_size_label,
                font_size_legend=font_size_legend,
            )
    def time_to_freq(self):
        """Performs the Fourier Transform and stores the resulting field in a VectorField of DataFreq objects.
        Parameters
        ----------
        self : VectorField
            a VectorField object
        Returns
        -------
        a VectorField object
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.VectorField", fromlist=["VectorField"])
        VectorField = module.VectorField

        comp_dict = dict()
        for key, comp in self.components.items():
            comp_dict[key] = comp.time_to_freq()

        return VectorField(name=self.name, symbol=self.symbol, components=comp_dict)
