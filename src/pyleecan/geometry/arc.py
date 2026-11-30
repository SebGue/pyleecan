    # -*- coding: utf-8 -*-
    from numpy import sqrt, angle, exp, sign


    def comp_distance(self, Z):
        """Compute the distance of a point to the Arc

        Parameters
        ----------
        self : Arc
            An Arc object
        Z : complex
            Complex coordinate of the point

        Returns
        -------
        D : float
            distance of a point to the Segment
        """

        Zc = self.get_center()
        Z2 = Z - Zc

        A1 = self.get_angle()
        A2 = angle(Z2 * exp(-1j * angle(self.get_begin() - Zc)))

        if sign(A1) == sign(A2) and abs(A2) < abs(A1):
            # The point is on the correct side of the arc
            D1 = abs(sqrt(Z2.real**2 + Z2.imag**2) - self.comp_radius())
            return D1
        else:
            D2 = abs(Z - self.get_begin())
            D3 = abs(Z - self.get_end())
            D4 = abs(Z - self.get_middle())
            return min([D2, D3, D4])
    from numpy import abs, pi, sqrt, sin


    MAXSEG_default = 5


    def comp_maxseg(self, elementsize, maxseg_amp):
        """
        Computes the number of segments per arc degrees in
        function of the elementsize of the region

        Parameters
        ----------
        self : Arc
            An Arc object
        elementsize : float
            max element size parameter
        maxseg_amp : float
            amplifying factor

        Returns
        -------
        maxseg : float
            number of segments per arc degrees
        """

        if elementsize == 0:
            # taking default maximum segment value
            maxseg = MAXSEG_default

        else:
            angle = self.get_angle(is_deg=True)
            begin = self.get_begin()
            end = self.get_end()

            if abs(angle) == 180:
                l_arc = pi * abs(begin - end) / 2
            elif abs(angle) == 90:
                l_arc = pi / 2 * abs(begin - end) / sqrt(2)
            else:
                l_arc = abs((begin - end) / (2 * sin(angle / 2 * pi / 180))) * abs(
                    angle * pi / 180
                )

            n_seg = l_arc / elementsize

            maxseg = abs(min(MAXSEG_default, abs(angle / n_seg * maxseg_amp)))

        return maxseg
