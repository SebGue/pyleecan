    # -*-- coding: utf-8 -*
    def discretize(self, Npoint=-1):
        """Returns the discretize version of the SurfLine

        Parameters
        ----------
        self: SurfLine
            A SurfLine object
        Npoint : int
            Number of point on each line (Default value = -1 => use the line default discretization)

        Returns
        -------
        point_list : list
            List of complex coordinates
        """
        # check if the SurfLine is correct
        self.check()
        # getting lines that delimit the SurfLine
        lines = self.get_lines()
        if lines[0].get_begin() == lines[-1].get_end():
            closed = True
        else:
            closed = False

        point_list = list()
        for line in lines:
            if Npoint == -1:
                point_list.extend(line.discretize())
            else:
                point_list.extend(line.discretize(Npoint))
            if line != lines[-1]:
                point_list.pop()
            else:
                if closed:  # if the SurfLine is closed
                    point_list.pop()
        return point_list
    # -*- coding: utf-8 -*-
    def get_lines(self):
        """The list returned contains all the Line of the SurfLine

        Parameters
        ----------
        self : SurfLine
            A SurfLine object


        Returns
        -------
        line_list : list
            list of lines delimiting the surface

        """
        # Check if the surface is correct
        self.check()
        return self.line_list
    # -*- coding: utf-8 -*-
    from matplotlib.patches import Polygon

    from ....definitions import config_dict

    PATCH_COLOR = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR"]
    PATCH_EDGE = config_dict["PLOT"]["COLOR_DICT"]["PATCH_EDGE"]
    PATCH_COLOR_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR_ALPHA"]
    PATCH_EDGE_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_EDGE_ALPHA"]


    def get_patches(
        self,
        color=PATCH_COLOR,
        edgecolor=None,
        is_edge_only=False,
        linestyle=None,
        hatch=None,
    ):
        """Returns the PolarArc Patch to be display in matplotlib

        Parameters
        ----------
        self : SurfLine
            a SurfLine object
        color :
            the color of the patch (Default value = PATCH_COLOR)
        edgecolor :
            the edge color of the patch (Default value = PATCH_EDGE)
        is_edge_only: bool
            To set the transparancy of the face color to 0 and 1 for the edge color
        linestyle : str
            Line style of the edge {'-', '--', '-.', ':', '', (offset, on-off-seq), ...}
        hatch : str
            Set the hatching pattern: {'/', '\', '|', '-', '+', 'x', 'o', 'O', '.', '*'}

        Returns
        -------
        patch_list : list of matplotlib.patches.Polygon
            List of patches corresponding to the surface

        """

        # Set default color
        if edgecolor is None and not is_edge_only:
            edgecolor = PATCH_EDGE
        elif edgecolor is None and is_edge_only:
            edgecolor = PATCH_EDGE_ALPHA
        if is_edge_only:
            color = PATCH_COLOR_ALPHA
        if "--" in edgecolor:
            edgecolor = edgecolor.replace("-", "")
            linestyle = "--"

        # check if the SurfLine is correct
        self.check()
        line_list = self.get_lines()

        if len(line_list) == 0:
            return Polygon([], facecolor=color, edgecolor=edgecolor, hatch=hatch)

        Z_list = list()
        # For each Line discretize
        for line in line_list:
            Z_list += list(line.discretize())

        # abscissa coordinate
        Zr_list = list()
        # ordinate coordinate
        Zi_list = list()

        for ii in range(len(Z_list)):
            Zr_list.append(Z_list[ii].real)
            Zi_list.append(Z_list[ii].imag)
        point_list = list(zip(Zr_list, Zi_list))
        return [
            Polygon(
                point_list,
                facecolor=color,
                edgecolor=edgecolor,
                linestyle=linestyle,
                hatch=hatch,
            )
        ]
    from numpy import real, imag

    from ....Functions.init_fig import init_fig


    def plot_lines(self, fig=None, ax=None, is_show_fig=True):
        """Plot the SurfLine-Contour in a matplotlib fig
        (For plotting unclosed contour, for Polygon use plot method from Surface object)

        Parameters
        ----------
        self : SurfLine
            A SurfLine object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_show_fig : bool
            To call show at the end of the method

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax)
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")

        for line in self.line_list:
            line.plot(fig=fig, ax=ax)

        # Axis Setup
        ax.axis("equal")

        if is_show_fig:
            fig.show()
        return fig, ax
