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
    from ....Functions.Load.import_class import import_class


    def convert_to_UD(self):
        """Convert the hole to HoleUD"""
        HoleUD = import_class("pyleecan.Classes", "HoleUD")
        surf_list = self.build_geometry()
        magnet_dict = self.get_magnet_dict()
        magnetization_dict = self.comp_magnetization_dict()

        return HoleUD(
            surf_list=surf_list,
            magnet_dict=magnet_dict,
            Zh=self.Zh,
            mat_void=self.mat_void,
            magnetization_dict_offset=magnetization_dict,
        )
    from ....Methods import ParentMissingError


    def get_is_stator(self):
        """Return True if the parent lamination is stator and False if is a rotor

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        is_stator: bool
            True if the Lamination is a stator and False if not
        """

        if self.parent is not None:
            return self.parent.is_stator
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")
    from ....Methods.Slot.Hole import MagnetIndexError


    def get_magnet_by_id(self, index):
        """Return the magnet at the corresponding index
        returns None is the magnet is None
        Raise error if the hole doesn't have a magnet for the corresponding index

        Parameters
        ----------
        self : Hole
            A Hole object
        index : int
            Index of the magnet to return
        Returns
        -------
        magnet : Magnet
            Magnet object (or None)
        """

        label = "magnet_" + str(index)
        if hasattr(self, label):
            return getattr(self, label)
        elif hasattr(self, "magnet_dict") and label in self.magnet_dict:
            return self.magnet_dict[label]
        else:
            raise MagnetIndexError(
                "Hole of type " + str(type(self)) + " has no magnet " + label
            )
    def get_magnet_dict(self):
        """Return a dictionary with all the magnets of the Hole

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        magnet_dict : {Magnet}
            Dictionary of magnet (key = magnet_X, value= Magnet or None)
        """

        if hasattr(self, "magnet_dict"):
            return self.magnet_dict
        else:
            ii = 0
            magnet_dict = dict()
            while hasattr(self, "magnet_" + str(ii)):
                magnet_dict["magnet_" + str(ii)] = getattr(self, "magnet_" + str(ii))
                ii += 1
            return magnet_dict
