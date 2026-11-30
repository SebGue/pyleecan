    # -*- coding: utf-8 -*-
    from ....Methods.Geometry.Arc3 import *


    def check(self):
        """assert that the arc is correct (begin != end)

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        None

        Raises
        ------
        PointArc3Error
            The beginning point and the ending point of an Arc3
            can't be the same

        """

        if self.begin == self.end or (abs(self.begin) == 0 and abs(self.end) == 0):
            raise PointArc3Error(
                "The beginning point and the ending point of an " "Arc3 can't be the same"
            )
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_length(self):
        """Compute the length of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        length: float
            length of the arc
        """

        self.check()

        R = self.comp_radius()

        # Half circle
        return float(pi * R)
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def comp_radius(self):
        """Compute the radius of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        radius: float
            radius of the arc

        """

        self.check()

        z1 = self.begin
        z2 = self.end

        return np_abs(z1 - z2) / 2.0  # Radius of the arc
    # -*- coding: utf-8 -*-

    from numpy import angle as np_angle, exp, linspace, pi

    from ....Methods.Machine import ARC_NPOINT_D
    from ....Methods.Geometry.Arc3 import NbPointArc3DError


    def discretize(self, nb_point=ARC_NPOINT_D):
        """Return the discretize version of the Arc.
        Begin and end are always return

        Parameters
        ----------
        self : Arc3
            An Arc3 object
        nb_point : int
            Number of points to add to discretize the arc (Default value = ARC_NPOINT_D)

        Returns
        -------
        list_point: list
            list of complex coordinate of the points

        Raises
        ------
        NbPointArc1DError
            nb_point must be an integer >=0
        """

        # Check that the Arc is correct
        self.check()
        if not isinstance(nb_point, int):
            raise NbPointArc3DError("discretize : nb_point must be an integer")
        if nb_point < 0:
            raise NbPointArc3DError("nb_point must be >=0")

        # We use the complex representation of the point
        z1 = self.begin
        zc = self.get_center()
        R = self.comp_radius()

        # Generation of the point by rotation
        if self.is_trigo_direction:  # Top
            t = linspace(0, pi, nb_point + 2)
        else:  # Bottom
            t = linspace(0, -pi, nb_point + 2)
        list_point = R * exp(1j * t)

        # Geometric transformation : return to the main axis
        list_point = list_point * exp(1j * np_angle(z1 - zc)) + zc

        return list_point
