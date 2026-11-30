    # -*- coding: utf-8 -*-

    from numpy import pi


    def get_angle(self, is_deg=False):
        """Return the angle of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object
        is_deg: bool
            True to convert to degree

        Returns
        -------
        angle: float
            Angle of the arc
        """

        if self.is_trigo_direction:
            sign = 1
        else:
            sign = -1

        if is_deg:
            return sign * 180
        else:
            return sign * pi
    # -*- coding: utf-8 -*-


    def get_begin(self):
        """Return the begin point of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        begin: complex
            Begin point of the Arc3
        """

        return self.begin
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs


    def get_center(self):
        """Return the center of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        Zc: complex
            Complex coordinates of the center of the Arc3
        """

        self.check()

        # the center is on the bisection of [begin, end]
        z1 = self.begin
        z2 = self.end

        Zc = (z1 + z2) / 2.0

        # Return (0,0) if the point is too close from 0
        if np_abs(Zc) < 1e-6:
            Zc = 0

        return Zc
    # -*- coding: utf-8 -*-


    def get_end(self):
        """Return the end point of the arc

        Parameters
        ----------
        self : Arc3
            An Arc3 object

        Returns
        -------
        end: complex
            Complex coordinates of the end point of the Arc3
        """

        return self.end
