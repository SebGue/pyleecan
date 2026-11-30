    # -*- coding: utf-8 -*-
    from numpy import pi
    from ....Methods.Geometry.Arc2 import *


    def check(self):
        """assert that the arc is correct (begin != center)

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        None

        Raises
        ------
        PointArc2Error
            The beginning point and the ending point of an Arc2
            can't be the same
        AngleArc2Error
            An Arc2 can't have a null opening angle
        """

        if self.begin == self.center or (abs(self.begin) == 0 and abs(self.center) == 0):
            raise PointArc2Error
            ("The beginning point and the center of an Arc2 can't be the same")
        if self.angle == 0:
            raise AngleArc2Error("An arc can't have a null opening angle")
        if self.angle == 2 * pi:
            raise AngleArc2Error("You can't draw a circle with an Arc2")
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_length(self):
        """Compute the length of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        length: float
            length of the arc
        """

        R = abs(self.comp_radius())  # Radius of the arc
        angle = self.angle

        # 2*pi*R is the length of the total circle
        # The arc is an alpha / 2pi portion of the cercle
        return float(2 * pi * R * (abs(angle) / (2 * pi)))
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_radius(self):
        """Compute the radius of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        radius: float
            radius of the arc
        """

        self.check()

        z1 = self.begin
        zc = self.center
        return float(np_abs(z1 - zc))  # Radius of the arc
    # -*- coding: utf-8 -*-
    from numpy import angle as np_angle, exp, linspace

    from ....Methods.Machine import ARC_NPOINT_D
    from ....Methods.Geometry.Arc2 import NbPointArc2DError


    def discretize(self, nb_point=ARC_NPOINT_D):
        """Return the discretize version of the Arc.
        Begin and end are always returned

        Parameters
        ----------
        self : Arc2
            An Arc2 object
        nb_point : int
            Number of points to add to discretize the arc (Default value = ARC_NPOINT_D)

        Returns
        -------
        list_point: list
            list of complex coordinate of the points

        Raises
        ------
        NbPointArc2DError
            nb_point must be an integer >=0
        """

        self.check()
        if not isinstance(nb_point, int):
            raise NbPointArc2DError("discretize : nb_point must be an integer")
        if nb_point < 0:
            raise NbPointArc2DError("nb_point must be >=0")

        # We use the complex representation of the point
        z1 = self.begin
        zc = self.center

        # Geometric transformation : center is the origine, angle(begin) = 0
        Zstart = (z1 - zc) * exp(-1j * np_angle(z1 - zc))

        # Generation of the point by rotation
        t = linspace(0, self.angle, nb_point + 2)
        list_point = Zstart * exp(1j * t)

        # Geometric transformation : return to the main axis
        list_point = list_point * exp(1j * np_angle(z1 - zc)) + zc

        return list_point
    # -*- coding: utf-8 -*-

    from numpy import pi


    def get_angle(self, is_deg=False):
        """Return the angle of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object
        is_deg: bool
            True to convert to degree

        Returns
        -------
        angle: float
            Angle of the arc
        """

        if is_deg:
            return self.angle * 180 / pi
        else:
            return self.angle
    # -*- coding: utf-8 -*-


    def get_begin(self):
        """Return the begin point of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        begin: complex
            begin point of the Arc2
        """

        return self.begin
    # -*- coding: utf-8 -*-


    def get_center(self):
        """Return the center point of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        center: complex
            center point of the Arc2
        """

        return self.center
    # -*- coding: utf-8 -*-
    from numpy import abs as np_abs, exp


    def get_end(self):
        """Return the end of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        end: complex
            Complex coordinates of the end of the Arc2
        """

        self.check()

        # the center is on the bisection of [begin, end]
        z1 = self.begin
        zc = self.center
        angle = self.angle

        # Geometric transformation : center is the origine (-zc)
        # Then rotation of begin of the correct angle (*exp(i*pi*angle))
        # Then return to the main axis (+zc)
        z2 = (z1 - zc) * exp(1j * angle) + zc

        # Return (0,0) if the point is too close from 0
        if np_abs(z2) < 1e-6:
            z2 = 0
        return z2
