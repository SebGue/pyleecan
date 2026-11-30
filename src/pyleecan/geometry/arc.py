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
