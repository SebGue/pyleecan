    # -*- coding: utf-8 -*-


    def discretize(self):
        """Return the discretize version of the Circle.

        Parameters
        ----------
        self : Circle
            A Circle Object

        nb_point : int
            Number of point on the circle

        Returns
        -------
        point_list : list
            List of complex coordinate of the points

        """

        # check if the Circle is correct
        self.check()

        # getting Arc which delimit the Circle
        lines = self.get_lines()
        point_list = list()
        for line in lines:
            point_list.extend(line.discretize())
            point_list.pop()
        return point_list
    # -*- coding: utf-8 -*-
    from ....Classes.Arc3 import Arc3


    def get_lines(self):
        """Get the lines needed to draw the surface (2 Arc3)

        Parameters
        ----------
        self : Circle
            A circle Object

        Returns
        -------
        line_list: list
            Two arcs to draw the circle

        """
        # check if the circle is correct
        self.check()
        begin = self.center + self.radius
        end = self.center - self.radius
        # first half-circle
        line1 = Arc3(begin, end, True, prop_dict=self.prop_dict)
        # second half-circle
        line2 = Arc3(end, begin, True, prop_dict=self.prop_dict)
        return [line1, line2]
