    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs, angle as np_angle, exp


    def get_middle(self):
        """Return the point at the middle of the arc

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Returns
        -------
        Zmid: complex
            Complex coordinates of the middle of the Arc1
        """

        # We use the complex representation of the point
        z1 = self.begin
        z2 = self.end
        zc = self.get_center()

        # Geometric transformation : center is the origine, angle(begin) = 0
        Zstart = (z1 - zc) * exp(-1j * np_angle(z1 - zc))

        # Generation of the point by rotation
        alpha = self.get_angle()
        Zmid = Zstart * exp(1j * alpha / 2)

        # Geometric transformation : return to the main axis
        Zmid = Zmid * exp(1j * np_angle(z1 - zc)) + zc

        # Return (0,0) if the point is too close from 0
        if np_abs(Zmid) < 1e-6:
            Zmid = 0

        return Zmid
    def reverse(self):
        """Reverse the begin and end point of the Line

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Returns
        -------
        """

        end = self.end
        self.end = self.begin
        self.begin = end
        self.radius = -self.radius
        self.is_trigo_direction = not self.is_trigo_direction
    # -*- coding: utf-8 -*-
    from numpy import exp
    from ....Methods.Geometry.Arc1 import AngleRotationArc1Error


    def rotate(self, angle):
        """Rotation of the Arc1 of <angle> rad with 0 as the center

        Parameters
        ----------
        self : Arc1
            An Arc1 Object

        angle : float
            the angle of rotation [rad]

        Returns
        -------
        None
        """
        if not isinstance(angle, float) and not isinstance(angle, int):
            raise AngleRotationArc1Error("The angle must be a float or int ")

        # check if Arc1 is correct"
        self.check()

        # Modification from the rotation  of the object
        self.begin = self.begin * exp(1j * angle)
        self.end = self.end * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the begin/end

        Parameters
        ----------
        self : Arc1
            An Arc1 Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        self.begin = self.begin * scale_factor
        self.end = self.end * scale_factor
        self.radius = self.radius * scale_factor
    from numpy import pi


    def split_half(self, is_begin=True):
        """Cut the line in half (modify the object)

        Parameters
        ----------
        self : Arc1
            An Arc1 object
        is_begin : bool
            True to keep the part begin=>middle, False for the part middle=>end

        Returns
        -------
        """

        # Check that the center is the same
        Zc = self.get_center()

        if is_begin:
            self.end = self.get_middle()
        else:
            self.begin = self.get_middle()

        # Correct center if needed
        if abs(Zc - self.get_center()) > 1e-6:
            self.radius = -1 * self.radius
    from numpy import exp, angle, abs as np_abs

    DELTA = 1e-9  # To remove computing noise


    def split_point(self, Z1, is_begin=True):
        """Cut the Arc according to a point on the arc

        Parameters
        ----------
        self : Arc1
            An Arc1 object
        Z1 : complex
            Cutting point on the line
        is_begin : bool
            True to keep the part begin=>Z1, False for the part Z1=>end

        Returns
        -------
        """

        # Check if the point is on the circle
        Zc = self.get_center()
        R = self.comp_radius()
        if abs(np_abs(Z1 - Zc) - R) > 1e-6:
            raise Exception("Point is not on the line")

        # Check that the center is the same
        if is_begin:
            self.end = Z1
        else:
            self.begin = Z1

        # Correct center if needed
        if abs(Zc - self.get_center()) > 1e-6:
            self.radius = -1 * self.radius
    from ....Methods.Geometry.Arc1 import PointTranslateArc1Error


    def translate(self, Zt):
        """Translate the Arc1 object

        Parameters
        ----------
        self : Arc1
            An Arc1 object

        Zt : complex
            Complex value for translation


        Returns
        -------
        None
        """
        if (
            not isinstance(Zt, complex)
            and not isinstance(Zt, int)
            and not isinstance(Zt, float)
        ):
            raise PointTranslateArc1Error(
                "The point must be a complex number or int or float"
            )

        # check if the Arc1 is correct
        self.check()

        # Modification from the translation of Arc1
        self.begin = self.begin + Zt
        self.end = self.end + Zt
