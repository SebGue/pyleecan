    def comp_height(self):
        """Compute the height of the Hole (Rmax-Rmin)

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        H : float
            Height of the hole

        """

        (Rmin, Rmax) = self.comp_radius()
        return Rmax - Rmin
    from numpy import pi


    def comp_magnetization_dict(self, is_north=True):
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : Hole
            a Hole object
        is_north: True
            True: comp north magnetization, else add pi [rad]

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        if self.magnetization_dict_offset is not None:
            mag_dict = self.magnetization_dict_offset.copy()
            if not is_north:
                for key in mag_dict.keys():
                    mag_dict[key] += pi
            return mag_dict
        else:
            return dict()
    from numpy import abs as np_abs


    def comp_radius(self):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole

        """

        surf_list = self.build_geometry()
        point_list = list()
        for surf in surf_list:
            for curve in surf.get_lines():
                point_list.extend(curve.discretize())

        abs_list = [np_abs(point) for point in point_list]
        Rmax = max(abs_list)
        Rmin = min(abs_list)
        return (Rmin, Rmax)
    # -*- coding: utf-8 -*-


    def comp_surface(self):
        """Compute the Hole total surface (by numerical computation).

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        S : float
            Slot total surface [m**2]

        """

        surf_list = self.build_geometry()
        S = 0
        for surf in surf_list:
            S += surf.comp_surface()

        return S
