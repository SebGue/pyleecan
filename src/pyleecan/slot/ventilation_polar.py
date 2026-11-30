    from numpy import arcsin, exp, sqrt


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Hole.

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """

        Z1 = (self.H0) * exp(1j * (self.Alpha0 - self.W1 / 2))
        Z2 = (self.H0 + self.D0) * exp(1j * (self.Alpha0 - self.W1 / 2))
        Z3 = (self.H0 + self.D0) * exp(1j * (self.Alpha0 + self.W1 / 2))
        Z4 = (self.H0) * exp(1j * (self.Alpha0 + self.W1 / 2))
        Zc = (self.H0 + (self.D0 / 2)) * exp(1j * self.Alpha0)

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Zc"] = Zc
        return point_dict
    # -*- coding: utf-8 -*-

    from numpy import exp, pi

    from ....Classes.PolarArc import PolarArc
    from ....Methods.Slot.VentilationPolar import *
    from ....Functions.labels import VENT_LAB


    def build_geometry(self, alpha=0, delta=0):
        """Compute the curve needed to plot the ventilations

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : complex
            Complex for translation (Default value = 0)

        Returns
        -------
        surf_list: list
            A list of PolarArc

        Raises
        _______
        PolarArcBuildGeometryError
            The parameter 'sym' must be an integer > 0
            The parameter 'alpha' must be an int or float
            The parameter 'delta' must be a complex or float or int number
        """

        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        RTS_id = "R" + str(R_id) + "-T0-S0"
        vent_label = lam_label + "_" + surf_type + "_" + RTS_id

        # checking if the param have good type
        if type(alpha) not in [int, float]:
            raise PolarArcBuildGeometryError(
                "The parameter 'alpha' must be an int or float"
            )
        if type(delta) not in [complex, int, float]:
            raise PolarArcBuildGeometryError(
                "The parameter 'delta' must be a complex or float or int number"
            )

        surf_list = list()
        # Modulo on Alpha for sym
        Alpha0 = self.Alpha0 % (2 * pi / self.Zh)
        Zc = (self.H0 + (self.D0 / 2)) * exp(1j * Alpha0)
        surf_list.append(
            PolarArc(
                point_ref=Zc,
                label=vent_label,
                angle=self.W1,
                height=self.D0,
            )
        )

        return surf_list
    # -*- coding: utf-8 -*-
    from ....Methods.Slot.VentilationPolar import *


    def check(self):
        """Make sure that the ventilation parameters are correctly set

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object

        Returns
        -------
        None

        Raises
        _______
        VentilationPolarInstanceError
            Zh must be a integer
            H0 must be a float or int
            D0 must be a float or int
            Alpha0 must be a float or int
        """

        if not isinstance(self.Zh, int):
            raise VentilationPolarInstanceError("Zh must be a integer")
        if not isinstance(self.H0, float) and not isinstance(self.H0, int):
            raise VentilationPolarInstanceError("H0 must be a float or int")
        if not isinstance(self.D0, float) and not isinstance(self.D0, int):
            raise VentilationPolarInstanceError("D0 must be a float or int")
        if not isinstance(self.Alpha0, float) and not isinstance(self.Alpha0, int):
            raise VentilationPolarInstanceError("Alpha0 must be a float or int")
    # -*- coding: utf-8 -*-


    def comp_radius(self):
        """Compute the radius of the two circle that contains all the ventilation
        ducts

        Parameters
        ----------
        self : VentilationPolar
            A VentilationPolar object

        Returns
        -------
        (Rmin, Rmax): tuple
            Tuple of circle radius [m]

        """

        self.check()

        Rmin = self.H0
        Rmax = self.D0 + self.H0

        return (Rmin, Rmax)
