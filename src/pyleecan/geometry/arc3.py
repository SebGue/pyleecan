    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs, angle as np_angle, exp, pi


    def get_middle(self):
        """Return the point at the middle of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        Zmid: complex
            Complex coordinates of the middle of the Arc3
        """

        # We use the complex representation of the point
        z1 = self.begin
        zc = self.get_center()
        R = self.comp_radius()

        # Generation of the point by rotation
        if self.is_trigo_direction:  # Top
            Zmid = R * exp(1j * pi / 2.0)
        else:  # Bottom
            Zmid = R * exp(-1j * pi / 2.0)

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
        self : Arc3
            An Arc3 object

        Returns
        -------
        """

        end = self.end
        self.end = self.begin
        self.begin = end
        self.is_trigo_direction = not self.is_trigo_direction
    # -*- coding: utf-8 -*-
    from numpy import exp
    from ....Methods.Geometry.Arc3 import AngleRotationArc3Error


    def rotate(self, angle):
        """Rotation of the Arc3 of angle

        Parameters
        ----------
        self : Arc3
            An Arc3 Object

        angle : float
            the angle of rotation [rad]


        Returns
        -------
        None
        """
        if not isinstance(angle, float) and not isinstance(angle, int):
            raise AngleRotationArc3Error("The angle must be a float or int ")

        # check if Arc3 is correct"
        self.check()

        # Modification from the rotation  of the object
        self.begin = self.begin * exp(1j * angle)
        self.end = self.end * exp(1j * angle)
    def scale(self, scale_factor):
        """Scale the coordinates of the begin/end

        Parameters
        ----------
        self : Arc3
            An Arc3 Object
        scale_factor : float
            the Scale factor [-]

        Returns
        -------
        None
        """

        self.begin = self.begin * scale_factor
        self.end = self.end * scale_factor
    from numpy import pi

    from ....Classes.Arc2 import Arc2


    def split_half(self, is_begin=True):
        """Cut the line in half (modify the object Arc3 => Arc2)

        Parameters
        ----------
        self : Arc3
            An Arc3 object
        is_begin : bool
            True to keep the part begin=>middle, False for the part middle=>end

        Returns
        -------
        """

        if self.is_trigo_direction:
            sign = 1
        else:
            sign = -1

        if is_begin:
            arc = Arc2(begin=self.begin, center=self.get_center(), angle=sign * pi / 2)
        else:
            arc = Arc2(
                begin=self.get_middle(), center=self.get_center(), angle=sign * pi / 2
            )
        # Change the object type from Arc3 => Arc2
        self.__class__ = Arc2
        self.__dict__.update(arc.__dict__)
    from ....Classes.Arc1 import Arc1
    from numpy import pi, abs as np_abs

    DELTA = 1e-9  # To remove computing noise


    def split_point(self, Z1, is_begin=True):
        """Cut the Arc according to a point on the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object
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
            arc = Arc1(
                begin=self.begin,
                end=Z1,
                radius=R,
                is_trigo_direction=self.is_trigo_direction,
            )
        else:
            arc = Arc1(
                begin=Z1,
                end=self.end,
                radius=R,
                is_trigo_direction=self.is_trigo_direction,
            )
        # Correct radius sign if needed
        if arc.get_angle() > pi:
            arc.radius *= -1

        # Change the object type from Arc3 => Arc1
        self.__class__ = Arc1
        self.__dict__.update(arc.__dict__)
    from ....Methods.Geometry.Arc3 import PointTranslateArc3Error


    def translate(self, Zt):
        """Translate the Arc3 object with

        Parameters
        ----------
        self : Arc3
            An Arc3 object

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
            raise PointTranslateArc3Error(
                "The point must be a complex number or int or float"
            )

        # check if the Arc3 is correct
        self.check()

        # Modification from the translation of Arc3
        self.begin = self.begin + Zt
        self.end = self.end + Zt
