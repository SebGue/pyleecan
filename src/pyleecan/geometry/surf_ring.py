    # -*-- coding: utf-8 -*
    def discretize(self, Npoint=-1):
        """Returns the discretize version of the SurfRing

        Parameters
        ----------
        self: SurfRing
            A SurfRing object
        Npoint : int
            Number of point on each line (Default value = -1 => use the line default discretization)

        Returns
        -------
        point_list : list
            List of complex coordinates
        """
        # check if the SurfRing is correct
        self.check()
        # getting lines that delimit the SurfLine

        point_list = self.out_surf.discretize(Npoint=Npoint)
        point_list.extend(self.in_surf.discretize(Npoint=Npoint))
        return point_list
    # -*- coding: utf-8 -*-
    def get_lines(self):
        """The list returned contains all the Line of the SurRing

        Parameters
        ----------
        self : SurfRing
            A SurfRing object


        Returns
        -------
        line_list : list
            list of lines delimiting the surface

        """
        line_list = list()
        line_list.extend(self.out_surf.get_lines())
        line_list.extend(self.in_surf.get_lines())
        return line_list
