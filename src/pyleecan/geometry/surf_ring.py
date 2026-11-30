    # -*-- coding: utf-8 -*
    def discretize(self, Npoint=-1):
        """Returns the discretize version of the SurfRing

        Parameters
        ----------
        self: SurfRing
            A SurfRing object
        Npoint : int
            Number of point on each line (Default value = -1 => use the line default discretization)

        Returns
        -------
        point_list : list
            List of complex coordinates
        """
        # check if the SurfRing is correct
        self.check()
        # getting lines that delimit the SurfLine

        point_list = self.out_surf.discretize(Npoint=Npoint)
        point_list.extend(self.in_surf.discretize(Npoint=Npoint))
        return point_list
    # -*- coding: utf-8 -*-
    def get_lines(self):
        """The list returned contains all the Line of the SurRing

        Parameters
        ----------
        self : SurfRing
            A SurfRing object


        Returns
        -------
        line_list : list
            list of lines delimiting the surface

        """
        line_list = list()
        line_list.extend(self.out_surf.get_lines())
        line_list.extend(self.in_surf.get_lines())
        return line_list
    # -*- coding: utf-8 -*-
    from ....definitions import config_dict

    PATCH_EDGE = config_dict["PLOT"]["COLOR_DICT"]["PATCH_EDGE"]
    PATCH_COLOR = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR"]
    PATCH_COLOR_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR_ALPHA"]
    PATCH_EDGE_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_EDGE_ALPHA"]


    def get_patches(
        self, color=PATCH_COLOR, edgecolor=None, is_edge_only=False, linestyle=None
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

        Returns
        -------
        patch_list : list of matplotlib.patches.Polygon
            List of patches corresponding to the surface

        """
        patch_list = self.out_surf.get_patches(
            color=color, edgecolor=edgecolor, is_edge_only=is_edge_only, linestyle=linestyle
        )
        # No color for inner surface
        patch_list.extend(
            self.in_surf.get_patches(
                is_edge_only=is_edge_only, edgecolor=edgecolor, linestyle=linestyle
            )
        )
        return patch_list
    from numpy import real, imag

    from ....Functions.init_fig import init_fig


    def plot_lines(self, fig=None, ax=None):
        """Plot the SurfRing-Contour in a matplotlib fig
        (For plotting unclosed contour, for Polygon use plot method from Surface object)

        Parameters
        ----------
        self : SurfRing
            A SurfRing object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data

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

        points = self.out_surf.discretize(10)
        for idx in range(len(points) - 1):
            z1 = points[idx]
            z2 = points[idx + 1]
            x1 = real(z1)
            y1 = imag(z1)
            x2 = real(z2)
            y2 = imag(z2)
            ax.plot([x1, x2], [y1, y2], "k")

        points = self.in_surf.discretize(10)
        for idx in range(len(points) - 1):
            z1 = points[idx]
            z2 = points[idx + 1]
            x1 = real(z1)
            y1 = imag(z1)
            x2 = real(z2)
            y2 = imag(z2)
            ax.plot([x1, x2], [y1, y2], "k")

        # Axis Setup
        ax.axis("equal")

        fig.show()
        return fig, ax
