    # -*- coding: utf-8 -*-
    from ....Functions.labels import WIND_LAB, BAR_LAB

    from ....Classes.LamSlotWind import LamSlotWind


    def build_geometry(self, sym=1, alpha=0, delta=0, is_circular_radius=False):
        """Build geometry of the LamSquirrelCage

        Parameters
        ----------
        self :
            LamSquirrelCage Object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii

        Returns
        -------
        surf_list: list
            list of surfaces

        """
        surf_list = LamSlotWind.build_geometry(
            self, sym=sym, is_circular_radius=is_circular_radius, alpha=alpha, delta=delta
        )

        # Adapt the label
        for surf in surf_list:
            if WIND_LAB in surf.label:
                surf.label = surf.label.replace(WIND_LAB, BAR_LAB)

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Classes.CondType21 import CondType21
    from ....Classes.LamSlotWind import LamSlotWind
    from ....Methods.Machine.LamSquirrelCage import *


    def check(self):
        """Check that the Lamination object is correct

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        None

        Raises
        _______
        SCC_NotARotor
            A LamSquirrelCage Lamination can't be a stator
        SCC_WrongCond
            A LamSquirrelCage's conductor must be a type 2_1
        """

        LamSlotWind.check(self)

        if self.is_stator:
            raise SCC_NotARotor("A LamSquirrelCage Lamination can't be " "a stator")

        if not isinstance(self.winding.conductor, CondType21):
            raise SCC_WrongCond("A LamSquirrelCage's conductor must be " "a type 2_1")
    def comp_angle_d_axis(self):
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        return 0
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_length_ring(self):
        """Computation of the squirrel cage end-ring average perimeter (circumferential length)

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        Lring: float
            Length of the ring [m]

        """

        # calculation of the average radius of the center of the end-ring (distance to z-axis of the electrical machine)
        Rmw = self.slot.comp_radius_mid_active()

        return 2 * pi * Rmw
