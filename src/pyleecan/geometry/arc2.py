    # -*- coding: utf-8 -*-
    from numpy import abs as np_abs, angle as np_angle, exp


    def get_middle(self):
        """Return the point at the middle of the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Returns
        -------
        Zmid: complex
            Complex coordinates of the middle of the Arc2
        """

        self.check()

        # We use the complex representation of the point
        z1 = self.begin
        zc = self.center

        # Geometric transformation : center is the origine, angle(begin) = 0
        Zstart = (z1 - zc) * exp(-1j * np_angle(z1 - zc))

        # Generation of the point by rotation
        Zmid = Zstart * exp(1j * self.angle / 2.0)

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
        self : Arc2
            An Arc2 object

        Returns
        -------
        """

        self.begin = self.get_end()
        self.angle = -self.angle
    # -*- coding: utf-8 -*-
    from numpy import exp
    from ....Methods.Geometry.Arc2 import AngleRotationArc2Error


    def rotate(self, angle):
        """Rotation of the Arc2 of angle

        Parameters
        ----------
        self : Arc2
            An Arc2 Object

        angle : float
            the angle of rotation [rad]

        Returns
        -------
        None
        """
        if not isinstance(angle, float) and not isinstance(angle, int):
            raise AngleRotationArc2Error("The angle must be a float or int")

        # check if Arc2 is correct"
        self.check()

        # Modification from the rotation  of the object
        self.begin = self.begin * exp(1j * angle)
        self.center = self.center * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the begin/end

        Parameters
        ----------
        self : Arc2
            An Arc2 Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        self.begin = self.begin * scale_factor
        self.center = self.center * scale_factor
    def split_half(self, is_begin=True):
        """Cut the line in half (modify the object)

        Parameters
        ----------
        self : Arc2
            An Arc2 object
        is_begin : bool
            True to keep the part begin=>middle, False for the part middle=>end

        Returns
        -------
        """

        if not is_begin:
            self.begin = self.get_middle()
        self.angle = self.angle / 2
    from numpy import exp, angle, abs as np_abs

    DELTA = 1e-9  # To remove computing noise


    def split_point(self, Z1, is_begin=True):
        """Cut the Arc according to a point on the arc

        Parameters
        ----------
        self : Arc2
            An Arc2 object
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

        if is_begin:
            self.angle = angle((Z1 - Zc) * exp(-1j * angle(self.begin)))
        else:
            self.angle = angle((self.get_end() - Zc) * exp(-1j * angle(Z1)))
            self.begin = Z1
    from ....Methods.Geometry.Arc2 import PointTranslateArc2Error


    def translate(self, Zt):
        """Translate the Arc2 object with

        Parameters
        ----------
        self : Arc2
            An Arc2 object

        Zt : complex
            Complex coordinates value for translation

        Returns
        -------
        None
        """
        if (
            not isinstance(Zt, complex)
            and not isinstance(Zt, int)
            and not isinstance(Zt, float)
        ):
            raise PointTranslateArc2Error(
                "The point must be a complex number or int or float"
            )

        # check if the Arc2 is correct
        self.check()

        # Modification from the translation of Arc2
        self.begin = self.begin + Zt
        self.center = self.center + Zt
