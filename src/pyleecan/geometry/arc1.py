    # -*- coding: utf-8 -*-
    from ....Methods.Geometry.Arc1 import *


    def check(self):
        """assert that the arc is correct (begin != end; radius !=0)

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Returns
        -------
        None

        Raises
        ------
        PointArc1Error
            The beginning point and the ending point of an Arc1
            can't be the same
        RadiusArc1Error
            An Arc1 can't have a null radius

        """

        if self.begin == self.end or (abs(self.begin) == 0 and abs(self.end) == 0):
            raise PointArc1Error(
                "The beginning point and the ending "
                + "point of an Arc1 can't be "
                + "the same"
            )
        if self.radius == 0:
            raise RadiusArc1Error("An Arc1 can't have a null radius")
    # -*- coding: utf-8 -*-
    from numpy import pi


    def comp_length(self):
        """Compute the length of the arc

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Returns
        -------
        length: float
            length of the arc
        """

        self.check()

        R = abs(self.radius)

        # alpha is the opening angle
        alpha = abs(self.get_angle())

        # 2*pi*R is the length of the total circle
        # The arc is an alpha / 2pi portion of the cercle
        return float(2 * pi * R * (alpha / (2 * pi)))
    # -*- coding: utf-8 -*-


    def comp_radius(self):
        """Compute the Radius of the Arc1 (for unification with other arc objects)

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Returns
        -------
        radius: float
            radius of the arc
        """

        self.check()

        return abs(self.radius)  # Radius of the arc
    # -*- coding: utf-8 -*-

    from numpy import angle as np_angle, exp, linspace

    from ....Methods.Machine import ARC_NPOINT_D
    from ....Methods.Geometry.Arc1 import NbPointArc1DError


    def discretize(self, nb_point=ARC_NPOINT_D):
        """Return the discretize version of the Arc.
        Begin and end are always returned

        Parameters
        ----------
        self : Arc1
            The Arc1 object to discretize
        nb_point :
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
            raise NbPointArc1DError("discretize : nb_point must be an integer")
        if nb_point < 0:
            raise NbPointArc1DError("nb_point must be >=0")

        # We use the complex representation of the point
        z1 = self.begin
        z2 = self.end
        zc = self.get_center()

        # Geometric transformation : center is the origin, angle(begin) = 0
        Zstart = (z1 - zc) * exp(-1j * np_angle(z1 - zc))
        Zend = (z2 - zc) * exp(-1j * np_angle(z1 - zc))

        # Generation of the point by rotation
        if self.is_trigo_direction:
            sign = 1
        else:
            sign = -1
        t = linspace(0, self.get_angle(), nb_point + 2)
        list_point = Zstart * exp(1j * t)

        # Geometric transformation : return to the main axis
        list_point = list_point * exp(1j * np_angle(z1 - zc)) + zc

        return list_point
