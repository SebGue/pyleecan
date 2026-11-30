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
