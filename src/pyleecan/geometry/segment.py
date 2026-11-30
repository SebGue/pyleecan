    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs

    from ....Functions.Geometry.inter_line_line import inter_line_line


    def intersect_line(self, Z1, Z2):
        """Return a list (0, 1 or 2 complex) of coordinates of the
        intersection of the segment with a line defined by two complex

        Parameters
        ----------
        self : Segment
            A Segment object

        Returns
        -------
        Z_list: list
            Complex coordinates of the intersection (if any,
            return [begin, end] if the segment is part of the line)
        """

        Z3 = self.begin
        Z4 = self.end

        Z_list = inter_line_line(Z1, Z2, Z3, Z4)
        if len(Z_list) == 0:
            # No intersection
            return []
        elif len(Z_list) == 1:
            # One intersect. Is it between begin and end or not ?
            Z_int = Z_list[0]
            Seg_len = self.comp_length()
            if np_abs(Z_int - Z3) <= Seg_len and np_abs(Z_int - Z4) <= Seg_len:
                return [Z_int]
            elif np_abs(Z_int - Z3) <= 1e-6 or np_abs(Z_int - Z4) <= 1e-6:
                # Zint is begin or end
                return [Z_int]
            else:
                return []
        elif len(Z_list) == 2:
            # The segment is on the line
            return [Z3, Z4]
    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def intersect_obj(self, other, is_on_line=True):
        """Find the intersection points between this line
        and another line object

        Parameters
        ----------
        self : Segment
            A Segment object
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
            inter_list = inter_line_circle(
                Z1=self.begin,
                Z2=self.end,
                R=abs(other.comp_radius()),
                Zc=other.get_center(),
            )
        else:
            inter_list = self.intersect_line(Z1=other.get_begin(), Z2=other.get_end())

        if not is_on_line:
            return inter_list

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
        self : Segment
            A Segment object

        Returns
        -------
        is_arc : bool
            False for Segment
        """

        return False
    # -*- coding: utf-8 -*-


    def is_on_line(self, Z):
        """Check is a point defined by its complex coordinate is on the segment

        Parameters
        ----------
        self : Segment
            A Segment object
        Z : complex
            Complex coordinate of the point

        Returns
        -------
        is_on_line : bool
            True if the point is on the segment
        """

        Z1 = self.begin
        Z2 = self.end
        Z3 = Z
        # Check if the points are aligned
        Z12 = Z1 - Z2
        Z13 = Z1 - Z3
        if abs(Z12.real * Z13.imag - Z12.imag * Z13.real) < 1e-10:
            K13 = Z12.real * Z13.real + Z12.imag * Z13.imag
            K12 = Z12.real * Z12.real + Z12.imag * Z12.imag
            if K13 >= 0 and K13 <= K12:
                return True
        return False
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
