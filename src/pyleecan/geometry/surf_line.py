    # -*- coding: utf-8 -*-
    def check(self):
        """assert the Surface is correct

        Parameters
        ----------
        self : SurfLine
            A SurfLine object

        Returns
        -------
        None
        """
        if self.line_list != []:
            for line in self.line_list:
                line.check()
    # -*- coding: utf-8 -*-
    def comp_length(self):
        """Compute the length of the SurfLine object

        Parameters
        ----------
        self : SurfLine
            A SurfLine object

        Returns
        -------
        length: float
            Length of the surface [m]


        """
        # check if the SurfLine is correct
        self.check()
        length = 0
        for line in self.line_list:
            length += line.comp_length()

        return length
    from numpy import array, sum, exp, angle, min as np_min, max as np_max, argmin


    def comp_point_ref(self, is_set=False):
        """Compute the point ref of the Surface

        Parameters
        ----------
        self : SurfLine
            A SurfLine object
        is_set: bool
            True to update the point_ref property

        Returns
        -------
        point_ref : complex
            the reference point of the surface
        """

        middle_array = array([line.get_middle() for line in self.get_lines()])
        point_ref = sum(middle_array) / middle_array.size

        # Use another method if the point is not is the surface
        if not self.is_inside(Z=point_ref, if_online=False):
            middle_array_abs = abs(middle_array)
            # Find "min abs" middle
            mid_id = argmin(middle_array_abs)
            Zmid = middle_array[mid_id]
            H = np_max(middle_array_abs) - np_min(middle_array_abs)

            point_ref = (abs(Zmid) + H / 100) * exp(1j * angle(Zmid))

        if is_set:
            self.point_ref = point_ref
        return point_ref
    # -*- coding: utf-8 -*-
    from ....Functions.Geometry.comp_surface_num import comp_surface_num


    def comp_surface(self, Ndisc=200):
        """Compute the SurfLine surface

        Parameters
        ----------
        self : SurfLine
            A SurfLine object
        Ndisc : int
            Number of point to discretize the lines

        Returns
        -------
        surf: float
            The SurfLine surface [m**2]

        """

        # Discretize the surface with lots of points to compute the surface numerically
        point_list = self.discretize(Ndisc)

        return comp_surface_num(point_list)
