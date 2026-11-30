    from numpy import array
    from ....Functions.init_fig import init_fig
    from ....Functions.Plot import TEXT_BOX


    def plot(
        self,
        fig=None,
        ax=None,
        is_arrow=False,
        linestyle="solid",
        linewidth=1,
        color="black",
        label=None,
        offset_label=0,
        fontsize=12,
    ):
        """Plot the segment

        Parameters
        ----------
        self : Segment
            A Segment object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_arrow : bool
            True to draw a double headed arrow instead of a line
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
        begin = self.get_begin()
        end = self.get_end()

        # Init fig
        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        if is_arrow:  # Plot as double headed arrow
            ax.annotate(
                text="",
                xy=(end.real, end.imag),
                xytext=(begin.real, begin.imag),
                arrowprops=dict(arrowstyle="<->", linewidth=linewidth, color=color),
            )
        else:  # Plot as a line
            points = array([begin, end])
            ax.plot(
                points.real,
                points.imag,
                linestyle=linestyle,
                linewidth=linewidth,
                color=color,
            )

        # Add the Label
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
    def reverse(self):
        """Reverse the begin and end point of the Line

        Parameters
        ----------
        self : Segment
            An Segment object

        Returns
        -------
        """

        end = self.end
        self.end = self.begin
        self.begin = end
    # -*- coding: utf-8 -*-
    from numpy import exp
    from ....Methods.Geometry.Segment import AngleRotationSegmentError


    def rotate(self, angle):
        """Rotation of the Segment of angle

        Parameters
        ----------
        self : Segment
            An Segment Object

        angle : float
            the angle of rotation [rad]

        Returns
        -------
        None

        """
        if not isinstance(angle, float) and not isinstance(angle, int):
            raise AngleRotationSegmentError("The angle must be a float or int ")

        # check if Segment is correct"
        self.check()

        # Modification from the rotation of the object
        self.begin = self.begin * exp(1j * angle)
        self.end = self.end * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the begin/end

        Parameters
        ----------
        self : Segment
            A Segment Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        self.begin = self.begin * scale_factor
        self.end = self.end * scale_factor
