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
