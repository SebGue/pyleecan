    # -*- coding: utf-8 -*-
    from ....Classes.Segment import Segment
    from ....Classes.Arc1 import Arc1


    def build_geometry(self):
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        curve_list: list
            Empty list (no lamination, only active surface)

        """

        return list()
    # -*- coding: utf-8 -*-

    from numpy import pi

    from ....Methods.Slot.Slot import SlotCheckError


    def check(self):
        """Check that the SlotM17 object is correct

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        None
        """
        if self.parent is None:
            raise SlotCheckError("SlotM17 must be inside a lamination")
        if self.Zs != 2:
            raise SlotCheckError("SlotM17 must have p=1")
        if not self.parent.is_internal:
            raise SlotCheckError("SlotM17 must be inside an internal lamination")
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_angle_opening(self):
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return pi
    # -*- coding: utf-8 -*-

    from numpy import cos


    def comp_height(self):
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.parent.Rext - self.parent.Rint
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_height_active(self):
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        return self.parent.Rext - self.parent.Rint
    # -*- coding: utf-8 -*-

    from numpy import sin, pi


    def comp_surface(self):
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return pi / 2 * (self.parent.Rext**2 - self.parent.Rint**2)
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_surface_active(self):
        """Compute the Slot inner active surface (by analytical computation)

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object

        Returns
        -------
        Swind: float
            Slot inner active surface [m**2]

        """

        return pi / 2 * (self.parent.Rext**2 - self.parent.Rint**2)
    # -*- coding: utf-8 -*-

    from numpy import linspace, zeros

    from ....Classes.Arc1 import Arc1
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine


    def get_surface_active(self, alpha=0, delta=0):
        """Return the full active surface

        Parameters
        ----------
        self : SlotM17
            A SlotM17 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)

        Returns
        -------
        surf_act: Surface
            Surface corresponding to the Active Area
        """

        self.check()
        # get the name of the lamination
        st = self.get_name_lam()
        Rext = self.parent.Rext
        Rint = self.parent.Rint

        Z1 = -Rext * 1j
        Z2 = Rext
        Z3 = Rext * 1j
        curve_list = list()
        curve_list.append(Arc1(Z1, Z2, Rext, True))
        curve_list.append(Arc1(Z2, Z3, Rext, True))
        if Rint == 0:
            curve_list.append(Segment(Z3, Z1))
        else:
            Z4 = Rint * 1j
            Z5 = Rint
            Z6 = -Rint * 1j
            curve_list.append(Segment(Z3, Z4))
            curve_list.append(Arc1(Z4, Z5, -Rint, False))
            curve_list.append(Arc1(Z5, Z6, -Rint, False))
            curve_list.append(Segment(Z6, Z1))

        surface = SurfLine(
            line_list=curve_list,
            label="Wind_" + st + "_R0_T0_S0",
            point_ref=Rint + (Rext - Rint) / 2,
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface
