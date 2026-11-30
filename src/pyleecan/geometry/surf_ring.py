    # -*- coding: utf-8 -*-
    def check(self):
        """assert the Surface is correct

        Parameters
        ----------
        self : SurfRing
            A SurfRing object

        Returns
        -------
        None
        """
        self.out_surf.check()
        self.in_surf.check()
    # -*- coding: utf-8 -*-
    def comp_length(self):
        """Compute the length of the SurfRing object (length of both surfaces)

        Parameters
        ----------
        self : SurfRing
            A SurfRing object

        Returns
        -------
        length: float
            Length of the surface [m]


        """
        return self.out_surf.comp_length() + self.in_surf.comp_length()
    from numpy import array, sum


    def comp_point_ref(self, is_set=False):
        """Compute the point ref of the Surface

        Parameters
        ----------
        self : SurfRing
            A SurfRing object
        is_set: bool
            True to update the point_ref property

        Returns
        -------
        point_ref : complex
            the reference point of the surface
        """

        point_list = list()
        out_lines = self.out_surf.get_lines()
        in_lines = self.in_surf.get_lines()
        # Compute the ref point as the barycenter of half the lines
        for line in out_lines[: len(out_lines) / 2]:
            point_list.append(line.get_middle())
        for line in in_lines[: len(in_lines) / 2]:
            point_list.append(line.get_middle())
        point_ref = sum(array(point_list)) / len(point_list)

        if is_set:
            self.point_ref = point_ref
        return point_ref
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the SurfRing surface

        Parameters
        ----------
        self : SurfRing
            A SurfRing object

        Returns
        -------
        surf: float
            The SurfRing surface [m**2]

        """

        Sout = self.out_surf.comp_surface()
        Sin = self.in_surf.comp_surface()

        assert Sout > Sin

        return Sout - Sin
