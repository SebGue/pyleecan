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
    # -*- coding: utf-8 -*-

    from ....Classes.LamSlot import LamSlot


    def comp_masses(self):
        """Compute the Lamination masses

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        M_dict: dict
            Lamination mass dictionary (Mtot, Mlam, Mwind, Mring) [kg]
        """

        if self.is_stator:
            lam_name = "Stator"
        else:
            lam_name = "Rotor"
        M_dict = LamSlot.comp_masses(self)

        if self.winding is not None:
            # Check
            if self.winding.conductor.cond_mat.struct.rho is None:
                mat_name = str(self.winding.conductor.cond_mat.name)
                raise Exception(
                    "Error: The "
                    + lam_name
                    + " winding conductor material ("
                    + mat_name
                    + ") is not fully defined. Please set struct.rho"
                )
            # Compute
            L_dict = self.comp_lengths_winding()
            Mwind = (
                self.winding.conductor.comp_surface_active()
                * self.get_Zs()
                * self.winding.conductor.cond_mat.struct.rho
                * L_dict["Lwht"]
            )
        else:
            Mwind = 0

        # Adding Short circuit ring
        # Check
        if self.ring_mat.struct.rho is None:
            mat_name = str(self.ring_mat.name)
            raise Exception(
                "Error: The "
                + lam_name
                + " Short circuit ring material ("
                + mat_name
                + ") is not fully defined. Please set struct.rho"
            )
        Sring = self.comp_surface_ring()
        Lring = self.comp_length_ring()
        Mring = Sring * Lring * self.ring_mat.struct.rho

        M_dict["Mtot"] += Mwind + Mring
        M_dict["Mwind"] = Mwind + Mring
        M_dict["Mring"] = Mring

        return M_dict
    # -*- coding: utf-8 -*-


    def comp_number_phase_eq(self):
        """Compute the equivalent number of phase

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        qb: float
            Zs/p
        """

        return self.slot.Zs / float(self.winding.p)
    from ....Functions.load import import_class


    def comp_periodicity_spatial(self):
        """Compute the periodicity factor of the lamination

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the lamination
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        # Reuse method from Lamination instead of LamSlotWind since winding periodicity is given by lamination periodicity
        Lamination = import_class("pyleecan.Classes", "Lamination")

        per_a, is_antiper_a = Lamination.comp_periodicity_spatial(self)

        return per_a, is_antiper_a
    from numpy import pi, sin


    def comp_resistance_wind(self, T=20):
        """Computation of the equivalent rotor resistance per phase of a cage winding with 'qs' number of phases

        Parameters
        ----------
        self : LamSquirrelCage
            A LamSquirrelCage object
        T : float
            mean winding temperature [°C], default value is 20°C

        Returns
        -------
        Rrot: float
            resistance of the rotor [Ohm]
        """
        # calculate resistance ring at T degC
        rho = self.ring_mat.elec.get_resistivity(T_op=T, T_ref=20)

        Sring = self.comp_surface_ring()
        lring = self.comp_length_ring()
        Zr = self.get_Zs()
        P = self.get_pole_pair_number()
        # total ring resistance (not yet divided by Zr to take average resistance seen by one bar)
        Rring = rho * lring / Sring

        # calculate resistance rod at T degC
        rho = self.winding.conductor.cond_mat.elec.get_resistivity(T_op=T, T_ref=20)

        # active surface inside slot
        Srod = self.winding.conductor.comp_surface_active()
        # total bar length inside lamination + outside lamination before end ring (#TODO Lewout should be 0 for molded cage, #TODO comp_length() should account for skew shape)
        lrod = self.comp_length() + 2 * self.winding.Lewout
        # bar resistance
        Rrod = rho * lrod / Srod

        # average physical resistance per rotor bar (not yet transfered on stator side, per stator phase)
        Rtot = Rrod + Rring / Zr / (2 * sin(pi * P / Zr) ** 2)

        return Rtot
