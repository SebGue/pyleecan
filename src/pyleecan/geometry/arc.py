    # -*- coding: utf-8 -*-
    from numpy import sqrt, angle, exp, sign


    def comp_distance(self, Z):
        """Compute the distance of a point to the Arc

        Parameters
        ----------
        self : Arc
            An Arc object
        Z : complex
            Complex coordinate of the point

        Returns
        -------
        D : float
            distance of a point to the Segment
        """

        Zc = self.get_center()
        Z2 = Z - Zc

        A1 = self.get_angle()
        A2 = angle(Z2 * exp(-1j * angle(self.get_begin() - Zc)))

        if sign(A1) == sign(A2) and abs(A2) < abs(A1):
            # The point is on the correct side of the arc
            D1 = abs(sqrt(Z2.real**2 + Z2.imag**2) - self.comp_radius())
            return D1
        else:
            D2 = abs(Z - self.get_begin())
            D3 = abs(Z - self.get_end())
            D4 = abs(Z - self.get_middle())
            return min([D2, D3, D4])
    from numpy import abs, pi, sqrt, sin


    MAXSEG_default = 5


    def comp_maxseg(self, elementsize, maxseg_amp):
        """
        Computes the number of segments per arc degrees in
        function of the elementsize of the region

        Parameters
        ----------
        self : Arc
            An Arc object
        elementsize : float
            max element size parameter
        maxseg_amp : float
            amplifying factor

        Returns
        -------
        maxseg : float
            number of segments per arc degrees
        """

        if elementsize == 0:
            # taking default maximum segment value
            maxseg = MAXSEG_default

        else:
            angle = self.get_angle(is_deg=True)
            begin = self.get_begin()
            end = self.get_end()

            if abs(angle) == 180:
                l_arc = pi * abs(begin - end) / 2
            elif abs(angle) == 90:
                l_arc = pi / 2 * abs(begin - end) / sqrt(2)
            else:
                l_arc = abs((begin - end) / (2 * sin(angle / 2 * pi / 180))) * abs(
                    angle * pi / 180
                )

            n_seg = l_arc / elementsize

            maxseg = abs(min(MAXSEG_default, abs(angle / n_seg * maxseg_amp)))

        return maxseg
    from numpy import abs, exp


    def draw_FEMM(
        self,
        femm,
        nodeprop=None,
        maxseg=None,
        element_size=None,
        propname=None,
        hide=False,
        group=None,
        is_draw=True,
    ):
        """Draw the Arc object in FEMM and assign the property

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        nodeprop :
            Nodal property
             (Default value = None)
        maxseg :
            Meshed with elements that span at most maxsegdeg degrees per element
             (Default value = None)
        propname :
            Boundary property ’propname’
             (Default value = None)
        hide :
            0 = not hidden in post-processor, 1 == hidden in post processor
             (Default value = False)
        group :
            the group the Arc1 object belongs
             (Default value = None)
        is_draw : bool
            1 to draw the list of surfaces given

        Returns
        -------
        None
        """

        # split if arc angle > 180
        angle = self.get_angle(is_deg=True)

        # Compute the coordinate of the nodes
        begin = self.get_begin()
        mid = self.get_middle()
        end = self.get_end()
        X1, Y1 = begin.real, begin.imag
        X2, Y2 = mid.real, mid.imag
        X3, Y3 = end.real, end.imag

        if is_draw:
            # Adding nodes
            femm.mi_addnode(X1, Y1)
            femm.mi_addnode(X3, Y3)

        femm.mi_selectnode(X1, Y1)
        femm.mi_setnodeprop(nodeprop, group)
        femm.mi_clearselected()

        femm.mi_selectnode(X3, Y3)
        femm.mi_setnodeprop(nodeprop, group)
        femm.mi_clearselected()

        if abs(angle) > 180:
            if is_draw:
                femm.mi_addnode(X2, Y2)

            femm.mi_selectnode(X2, Y2)
            femm.mi_setnodeprop(nodeprop, group)
            femm.mi_clearselected()

        # invert the nodes
        if angle < 0:
            angle = -angle
            X1, Y1, X3, Y3 = X3, Y3, X1, Y1

        if is_draw:
            if angle > 180:
                femm.mi_addarc(X1, Y1, X2, Y2, angle / 2, 2)
                femm.mi_addarc(X2, Y2, X3, Y3, angle / 2, 2)
            else:
                femm.mi_addarc(X1, Y1, X3, Y3, angle, 2)

        # Set Arc properties
        if angle > 180:
            cent = self.get_center()
            mid1 = cent + (mid - cent) * exp(1j * angle / 4)
            mid2 = cent + (mid - cent) * exp(-1j * angle / 4)
            femm.mi_selectarcsegment(mid1.real, mid1.imag)
            femm.mi_selectarcsegment(mid2.real, mid1.imag)
        else:
            femm.mi_selectarcsegment(X2, Y2)

        maxseg = self.comp_maxseg(element_size, maxseg)
        femm.mi_setarcsegmentprop(maxseg, propname, hide, group)
        femm.mi_clearselected()
    # -*- coding: utf-8 -*-

    from numpy import exp, pi, angle, abs as np_abs

    from ....Functions.Geometry.inter_line_circle import inter_line_circle


    def intersect_line(self, Z1, Z2):
        """Return a list (0, 1 or 2 complex) of coordinates of the
        intersection of the arc with a line defined by two complex

        Parameters
        ----------
        self : Arc
            An Arc object

        Returns
        -------
        Z_list: list
            Complex coordinates of the intersection (if any)
        """

        Zc = self.get_center()
        R = self.comp_radius()

        # Get intersetion between line and the full circle
        Zlist = inter_line_circle(Z1=Z1, Z2=Z2, R=R, Zc=Zc)

        # Keep only the points actually on the arc
        Zlist = [Z for Z in Zlist if self.is_on_line(Z)]

        # Order the intersection points (begin=>intersect1=>intersection2=>end)
        if len(Zlist) == 2:
            begin = self.get_begin()
            if np_abs(Zlist[0] - begin) < 1e-6:
                # First point is begin
                return Zlist
            if np_abs(Zlist[1] - begin) < 1e-6:
                # Second point is begin
                return Zlist[::-1]

            # Go to the coordinate system Zc as center, begin on X > 0 axis
            Z1 = (Zlist[0] - Zc) * exp(-1j * angle(begin - Zc))
            Z2 = (Zlist[1] - Zc) * exp(-1j * angle(begin - Zc))

            alpha = self.get_angle()
            A1 = angle(Z1) % (2 * pi)
            A2 = angle(Z2) % (2 * pi)
            # Check if Zlist needs to be reversed
            if alpha > 0 and A1 > A2:
                return Zlist[::-1]
            if alpha < 0 and A2 > A1:
                return Zlist[::-1]
        return Zlist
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
