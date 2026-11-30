    from numpy import arcsin, exp, sqrt


    def _comp_point_coordinate(self):
        """Compute the point coordinates needed to plot the Hole.

        Parameters
        ----------
        self : VentilationCirc
            A VentilationCirc object

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo()

        Z1 = (self.H0 - self.D0 / 2) * exp(1j * self.Alpha0)
        Z2 = (self.H0 + self.D0 / 2) * exp(1j * self.Alpha0)
        Zc = (self.H0) * exp(1j * self.Alpha0)

        point_dict = dict()
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Zc"] = Zc
        return point_dict
    from numpy import exp, pi
    from ....Methods.Slot.VentilationCirc import *
    from ....Functions.labels import VENT_LAB

    from ....Classes.Circle import Circle


    def build_geometry(self, alpha=0, delta=0):
        """Compute the curve needed to plot the ventilations

        Parameters
        ----------
        self : VentilationCirc
            A VentilationCirc object
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : complex
            Complex for translation (Default value = 0)

        Returns
        -------
        surf_list: list
            A list of Circle

        """
        lam_label = self.parent.get_label()
        R_id, surf_type = self.get_R_id()
        RTS_id = "R" + str(R_id) + "-T0-S0"
        vent_label = lam_label + "_" + surf_type + "_" + RTS_id

        # checking if the param have good type
        if type(alpha) not in [int, float]:
            raise CircleBuildGeometryError("The parameter 'alpha' must be an int or float")
        if type(delta) not in [complex, int, float]:
            raise CircleBuildGeometryError(
                "The parameter 'delta' must be a complex or float or int number"
            )

        surf_list = list()
        # Modulo on Alpha0 for sym
        Alpha0 = self.Alpha0 % (2 * pi / self.Zh)
        # The center
        Zc = self.H0 * exp(1j * Alpha0)
        # the radius of the circle on the VentilationCirc
        R = self.D0 / 2
        surf_list.append(
            Circle(
                point_ref=Zc,
                label=vent_label,
                radius=R,
                center=Zc,
            )
        )

        return surf_list
    from ....Methods.Slot.VentilationCirc import *
    from numpy import int32


    def check(self):
        """Make sure that the ventilation parameters are correctly set

        Parameters
        ----------
        self : VentilationCirc
            A VentilationCirc object

        Returns
        -------
        None

        Raises
        _______
        VentilationCircInstanceError
            Zh must be an integer
            H0 must be a float ot int
            D0 must be a float or int
            Alpha0 must be a float ot int
        """

        if not isinstance(self.Zh, (int, int32)):
            raise VentilationCircInstanceError("Zh must be an integer")
        if not isinstance(self.H0, (float, int)):
            raise VentilationCircInstanceError("H0 must be a float ot int ")
        if not isinstance(self.D0, (float, int)):
            raise VentilationCircInstanceError("D0 must be a float or int ")
        if not isinstance(self.Alpha0, (float, int)):
            raise VentilationCircInstanceError("Alpha0 must be a float ot int")
    # -*- coding: utf-8 -*-


    def comp_radius(self):
        """Compute the radius of the two circle that contains all the ventilation
        ducts

        Parameters
        ----------
        self : VentilationCirc
            A VentilationCirc object

        Returns
        -------
        (Rmin, Rmax): tuple
            Tuple of circle radius [m]

        """

        self.check()

        Rmin = self.H0 - self.D0 / 2.0
        Rmax = self.H0 + self.D0 / 2.0

        return (Rmin, Rmax)
