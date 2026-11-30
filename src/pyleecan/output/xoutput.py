    def insert(self, i, x):
        """
        Insert an item at a given position.
        The first argument is the index of the element before which to insert,
        so a.insert(0, x) inserts at the front of the list, and a.insert(len(a), x) is equivalent to a.append(x).
        """
        return self.output_list.insert(i, x)
    def items(self):
        """Returns self.xoutput_dict.items to behave like a dict"""

        return self.xoutput_dict.items()
    def keys(self):
        """Return xoutput_dict keys to behave like a dict"""
        if self.xoutput_dict is None:
            return list()
        else:
            return self.xoutput_dict.keys()
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from ....Methods.Output.XOutput import _get_symbol_data_


    def plot_generation(self, x_symbol, y_symbol, ax=None):
        """Plot every fitness values according to the two fitness

        Parameters
        ----------
        self : XOutput
        obj1 : str
            symbol of the ParamExplorer, the OptiObjective or the DataKeeper
        obj2 : str
            symbol of the ParamExplorer, the OptiObjective or the DataKeeper
        """

        # TODO define the colormap according to Pyleecan graphical chart
        # Colormap definition
        cm = LinearSegmentedColormap.from_list(
            "colormap",
            [(35 / 255, 89 / 255, 133 / 255), (250 / 255, 202 / 255, 56 / 255)],
            N=max(self["ngen"].result) + 1,
        )

        # Get fitness and ngen
        is_valid = np.array(self["is_valid"].result)
        ngen = np.array(self["ngen"].result)

        # Keep only valid values
        indx = np.where(is_valid)[0]

        ngen = ngen[indx]

        # get data and labels
        x_values, x_label = _get_symbol_data_(self, x_symbol, indx)
        y_values, y_label = _get_symbol_data_(self, y_symbol, indx)

        if ax is None:
            fig, ax = plt.subplots()

            # Plot fitness values
            scatter = ax.scatter(x_values, y_values, s=8, c=ngen, cmap=cm)

            # Add legend
            legend1 = ax.legend(
                *scatter.legend_elements(), loc="upper right", title="Generation"
            )
            ax.add_artist(legend1)

            # Extend xlim to give some space to the legend
            left, right = ax.get_xlim()
            ax.set_xlim(left, right + 0.2 * abs(right - left))

            ax.set_xlabel(x_label)
            ax.set_ylabel(y_label)
            ax.set_title("Fitness values for each individual")
            fig.show()

        else:
            # Plot fitness values
            scatter = ax.scatter(x_values, y_values, s=8, c=ngen, cmap=cm)

            # Add legend
            legend1 = ax.legend(
                *scatter.legend_elements(), loc="upper right", title="Generation"
            )
            ax.add_artist(legend1)

            # Extend xlim to give some space to the legend
            left, right = ax.get_xlim()
            ax.set_xlim(left, right + 0.2 * abs(right - left))

            ax.set_xlabel(x_label)
            ax.set_ylabel(y_label)
            ax.set_title("Fitness values for each individual")

            return ax
    import numpy as np

    from ....definitions import config_dict
    from ....Functions.init_fig import init_fig
    from ....Functions.SciDataTool.Plot.plot_2D import plot_2D
    from ....Methods.Output.XOutput import _get_symbol_data_

    COLORS = config_dict["PLOT"]["COLOR_DICT"]["COLOR_LIST"]
    COLORMAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]
    FONT_NAME = config_dict["PLOT"]["FONT_NAME"]
    FONT_SIZE_TITLE = config_dict["PLOT"]["FONT_SIZE_TITLE"]
    FONT_SIZE_LABEL = config_dict["PLOT"]["FONT_SIZE_LABEL"]
    FONT_SIZE_LEGEND = config_dict["PLOT"]["FONT_SIZE_LEGEND"]


    class PlotError(Exception):
        pass


    def plot_multi(
        self,
        x_symbol,
        y_symbol,
        c_symbol=None,
        cmap=None,
        plot_type="point",
        idx=None,
        fig=None,
        ax=None,
        title=None,
        is_show_fig=True,
        save_path=None,
        win_title=None,
    ):
        """2D Plot from a DataKeeper / OptiObjective / ParamExplorer as a function of another
        DataKeeper / OptiObjective / ParamExplorer

        Parameters
        ----------
        self : XOutput
            XOutput object
        x_symbol: str
            ParamExplorer or DataKeeper symbol
        y_symbol: str
            ParamExplorer or DataKeeper symbol
        c_symbol: str
            optional symbol to set the plot colors
        cmap: colormap
            optional colormap
        plot_type: str
            scatter or plot to chose plot type
        idx: slice
            To plot only some data
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            ax on which to plot the data
        title: str
            Figure or subfigure title according to ax
        is_show_fig : bool
            True to show figure after plot
        save_path : str
            full path of the png file where the figure is saved if save_path is not None
        win_title : str
            Title of the plot window

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot

        Raises
        ------
        PlotError
        """

        if idx is None:
            idx = slice(None)

        if plot_type not in ["point", "curve"]:
            raise PlotError(f"Unknown plot_type {plot_type}.")

        # get data and labels
        x_values, x_label = _get_symbol_data_(self, x_symbol, idx)
        y_values, y_label = _get_symbol_data_(self, y_symbol, idx)

        if c_symbol is None:
            colors = COLORS[0]
        else:
            # get the color data
            c_values, _ = _get_symbol_data_(self, c_symbol, idx)
            colors = c_values[:, np.newaxis]

        # add legend
        if c_symbol is not None:
            legends = [c_symbol]
        else:
            legends = []

        if cmap is None:
            cmap = COLORMAP

        (fig, ax, _, _) = init_fig(fig=fig, ax=ax, shape="rectangle")

        # call plot_2D function
        plot_2D(
            Xdatas=[x_values],
            Ydatas=[y_values],
            xlabel=x_label,
            ylabel=y_label,
            color_list=[colors],
            legend_list=legends,
            title=title,
            type_plot=plot_type,
            save_path=save_path,
            is_show_fig=is_show_fig,
            win_title=win_title,
            fig=fig,
            ax=ax,
            font_name=FONT_NAME,
            font_size_title=FONT_SIZE_TITLE,
            font_size_label=FONT_SIZE_LABEL,
            font_size_legend=FONT_SIZE_LEGEND,
        )
        return fig, ax
    import numpy as np
    import matplotlib.pyplot as plt
    from ....Classes.OptiObjective import OptiObjective
    from ....Methods.Output.XOutput import _get_symbol_data_


    def plot_pareto(
        self,
        x_symbol,
        y_symbol,
        c_symbol=None,
        cmap=None,
        ax=None,
        title=None,
        grid=False,
        is_show_fig=True,
        save_path=None,
    ):
        """Plot the pareto front for 2 objective functions

        Parameters
        ----------
        self : XOutput
        x_symbol : str
            symbol of the first objective function
        y_symbol: str
            symbol of the second objective function
        c_symbol: str
            optional symbol to set the plot colors
        cmap: colormap
            optional colormap
        is_show_fig : bool
            True to show figure after plot
        save_path : str
            full path of the png file where the figure is saved if save_path is not None
        """

        return self.parent.plot_pareto(
            x_symbol,
            y_symbol,
            c_symbol,
            cmap,
            ax,
            title,
            grid,
            is_show_fig,
            save_path,
        )
    def pop(self, i):
        """
        Remove the item at the given position in the list, and return it.
        If no index is specified, a.pop() removes and returns the last item in the list.
        """
        return self.list_output.pop(i)
    from sys import getsizeof


    def print_memory(self, tab_level=0, detail_level=1, is_print=True):
        """Print an estimation of the memory usage for each property of the object

        Parameters
        ----------
        self : XOutput
            An XOutput object
        tab_level : int
            Number of tab ("    ") to add before each line
        detail_level : int
            Select how many data to display (0: only object size, 1: object + properties, 2:object + detailed properties)
        is_print: bool
            True print, else return str

        Returns
        -------
        mem_str: str
            if is_print == False, return the string that descibe the memory usage of the object
        """

        tab = ""
        for _ in range(tab_level):
            tab += "    "

        mem_str = tab + "Total XOutput size: " + str(getsizeof(self)) + " o\n"
        if detail_level == 0:
            print(mem_str)
            return

        mem_str += tab + "Reference simulation:\n"
        mem_str += super(type(self), self).print_memory(
            tab_level=tab_level + 1, detail_level=detail_level, is_print=False
        )

        mem_str += "\nXOutput Data:\n"
        # Paramexplorer_list
        S1 = 0
        if self.paramexplorer_list is not None:
            for obj in self.paramexplorer_list:
                S1 += getsizeof(obj)
        mem_str += tab + "    paramexplorer_list: " + str(S1) + " o\n"
        # output_list
        S2 = 0
        out_list_str = ""
        if self.output_list is not None:
            for ii, obj in enumerate(self.output_list):
                S = getsizeof(obj)
                S2 += S
                out_list_str += (
                    tab + "        output_list[" + str(ii) + "]: " + str(S) + " o\n"
                )
                if detail_level > 2:
                    out_list_str += self.output_list[ii].print_memory(
                        tab_level=3, detail_level=detail_level - 2, is_print=False
                    )
        mem_str += tab + "    output_list: " + str(S2) + " o\n"
        mem_str += out_list_str
        # xoutput_dict
        S3 = 0
        if self.xoutput_dict is not None:
            for key, value in self.xoutput_dict.items():
                S3 += getsizeof(key) + getsizeof(value)
        mem_str += tab + "    xoutput_dict: " + str(S3) + " o\n"
        mem_str += tab + "    nb_simu: " + str(getsizeof(self.nb_simu)) + " o\n"

        if is_print:
            print(mem_str)
        else:
            return mem_str
    def remove(self, x):
        """
        Remove the first item from the list whose value is equal to x.
        It raises a ValueError if there is no such item.
        """
        return self.output_list.remove(x)
