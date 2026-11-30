    from ....Functions.Geometry.inter_circle_circle import inter_circle_circle

    # import matplotlib.pyplot as plt


    def intersect_obj(self, other, is_on_line=True):
        """Find the intersection points between this line
        and another line object

        Parameters
        ----------
        self : Arc
            An Arc object
        other : Line
            The other line object to intersect
        is_on_line : bool
            True to return only points that are on both Line objects

        Returns
        -------
        Z_list: list
            Complex coordinates of the intersection (if any)
        """

        if other.is_arc():
            inter_list = inter_circle_circle(
                Zc1=self.get_center(),
                Zc2=other.get_center(),
                R1=abs(self.comp_radius()),
                R2=abs(other.comp_radius()),
            )
        else:
            inter_list = self.intersect_line(Z1=other.get_begin(), Z2=other.get_end())

        if not is_on_line:
            return inter_list

        # Plot for debug
        # fig, ax = self.plot(color="r")
        # other.plot(fig=fig, ax=ax, color="b")
        # for ii, Z in enumerate(inter_list):
        #     ax.plot(Z.real, Z.imag, "rx", zorder=0)
        #     ax.text(Z.real, Z.imag, str(ii))
        # ax.plot(0, 0, "kx", zorder=0)
        # ax.text(0, 0, "O")
        # plt.show()

        # Keep only points on both lines
        Z_list = list()
        for Z in inter_list:
            if self.is_on_line(Z) and other.is_on_line(Z):
                Z_list.append(Z)

        return Z_list
    def is_arc(self):
        """Check if the line is an Arc

        Parameters
        ----------
        self : Arc
            An Arc object

        Returns
        -------
        is_arc : bool
            True for Arc
        """

        return True
    # -*- coding: utf-8 -*-

    from numpy import exp, pi, angle, abs as np_abs


    def is_on_line(self, Z):
        """Check is a point defined by its complex coordinate is on the arc

        Parameters
        ----------
        self : Arc
            An Arc object
        Z : complex
            Complex coordinate of the point

        Returns
        -------
        is_on_line : bool
            True if the point is on the arc
        """

        Zc = self.get_center()
        R = self.comp_radius()

        # Check if on the circle
        if abs(np_abs(Z - Zc) - R) > 1e-6:
            return False

        # Check if point is begin or end
        begin = self.get_begin()
        end = self.get_end()
        if np_abs(Z - begin) < 1e-6:
            return True
        if np_abs(Z - end) < 1e-6:
            return True

        # Go to the coordinate system Zc as center, begin on X > 0 axis
        Ze = (end - Zc) * exp(-1j * angle(begin - Zc))
        Z = (Z - Zc) * exp(-1j * angle(begin - Zc))

        alpha = self.get_angle()
        Ae = angle(Ze) % (2 * pi)
        Az = angle(Z) % (2 * pi)
        if alpha > 0:  # Trigo direction
            if Ae > Az:
                return True
            return False
        # Clockwise direction
        if Az > Ae:
            return True
        return False
    from numpy import array
    from ....Functions.init_fig import init_fig
    from ....Functions.Plot import TEXT_BOX


    def plot(
        self,
        fig=None,
        ax=None,
        linestyle="solid",
        linewidth=1,
        color="black",
        label=None,
        offset_label=0,
        fontsize=12,
    ):
        """Plot the Arc

        Parameters
        ----------
        self : Arc
            An Arc object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        linestyle : str
            Line of the line (solid, dotted...)
        linewidth : int
            Line Width
        color : str
            Color of the line
        label : str
            To add a label at the middle of the line
        offset_label : complex
            Complex value to shift the label from the middle
        fontsize : int
            Size of the font for the label (if any)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        # Init fig
        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        # Plot the line
        points = self.discretize(nb_point=10000)
        ax.plot(
            points.real, points.imag, linestyle=linestyle, linewidth=linewidth, color=color
        )

        # Add the label (if needed)
        if label is not None:
            Zmid = self.get_middle()
            ax.text(
                Zmid.real + offset_label.real,
                Zmid.imag + offset_label.imag,
                label,
                fontsize=fontsize,
                bbox=TEXT_BOX,
            )

        return fig, ax
