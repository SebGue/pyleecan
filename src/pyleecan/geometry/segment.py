    from numpy import exp, angle, abs as np_abs

    DELTA = 1e-9  # To remove computing noise


    def split_point(self, Z1, is_begin=True):
        """Cut the Segment according to a point on the segment

        Parameters
        ----------
        self : Segment
            An Segment object
        Z1 : complex
            Cutting point on the line
        is_begin : bool
            True to keep the part begin=>Z1, False for the part Z1=>end

        Returns
        -------
        """

        if not self.is_on_line(Z1):
            raise Exception("Point is not on the line")

        if is_begin:
            self.end = Z1
        else:
            self.begin = Z1
    from ....Methods.Geometry.Segment import PointTranslateSegmentError


    def translate(self, Zt):
        """Translate the Segment object

        Parameters
        ----------
        self : Segment
            An Segment object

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
            raise PointTranslateSegmentError(
                "The point must be a complex number or int or float"
            )

        # check if the Segment is correct
        self.check()

        # Modification from the translation of Segment
        self.begin = self.begin + Zt
        self.end = self.end + Zt
