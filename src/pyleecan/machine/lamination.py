    # -*- coding: utf-8 -*-


    def comp_surface_axial_vent(self):
        """Compute the Lamination axial vent

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Svent: float
            Surface of the Lamination's axial ventilation [m**2]

        """

        if len(self.axial_vent) > 0:
            return sum([vent.comp_surface() * vent.Zh for vent in self.axial_vent])
        else:
            return 0
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_surfaces(self):
        """Compute the Lamination surface (Total, Vent).

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        S_dict: dict
            Lamination surface dictionary (Slam, Svent, Syoke, Steeth, Sslot) [m**2]

        """
        if self.is_internal:
            ext_shape = self.bore
            int_shape = self.yoke
        else:
            ext_shape = self.yoke
            int_shape = self.bore

        # Surface of the external disk
        if ext_shape is not None:
            S_ext = ext_shape.comp_surface()
        else:
            S_ext = (self.Rext**2) * pi
        # Surface of the internal disk
        if int_shape is not None:
            S_int = int_shape.comp_surface()
        else:
            S_int = (self.Rint**2) * pi

        # Surface of lamination without hole
        Slam = S_ext - S_int

        # Surface of the ventilation ducts on the yoke
        Svent = self.comp_surface_axial_vent()

        # Compute notches surfaces
        Snotch = 0
        if self.notch is not None and len(self.notch) > 0:
            for notch in self.notch:
                Snotch += notch.comp_surface()

        return {
            "Slam": Slam - Svent - Snotch,
            "Svent": Svent,
            "Syoke": Slam,
            "Steeth": 0,
            "Sslot": 0,
            "Snotch": Snotch,
        }
    # -*- coding: utf-8 -*-

    from numpy import pi


    def comp_volumes(self):
        """Compute the volumes of the Lamination

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        V_dict: dict
            Volume of the Lamination (Vlam, Vvent, Vyoke, Vteeth) [m**3]

        """

        Lf = self.comp_length()  # Include radial ventilation ducts

        S_dict = self.comp_surfaces()
        Vvent = Lf * S_dict["Svent"]
        # L1 is without ventilation ducts (volume to compute masses)
        Vlam = self.L1 * S_dict["Slam"]
        Vyoke = self.L1 * S_dict["Syoke"]
        Vteeth = self.L1 * S_dict["Steeth"]
        return {"Vlam": Vlam, "Vvent": Vvent, "Vyoke": Vyoke, "Vteeth": Vteeth}
    from ....Functions.labels import STATOR_LAB, ROTOR_LAB
    from ....Methods import ParentMissingError


    def get_label(self, is_add_id=True):
        """Return the label of the lamination (Stator-0 for instance)

        Parameters
        ----------
        self : Lamination
            a Lamination object
        is_add_id : bool
            True to add the "-X" part

        Returns
        -------
        label : str
            Label of the lamination

        """

        if self.is_stator:
            label = STATOR_LAB
        else:
            label = ROTOR_LAB

        if is_add_id:
            if self.parent is not None:
                try:
                    lam_list = self.parent.get_lam_list(is_int_to_ext=True, key=label)
                    label += "-" + str(lam_list.index(self))
                except:
                    pass
            # else:
            #     raise ParentMissingError("Error: The slot is not inside a Lamination")

        return label
    from ....Functions.Winding.gen_phase_list import gen_name


    def get_name_phase(self):
        """Return the name of the winding phases

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        name_phase: list
            Empty list

        """
        if (
            not hasattr(self, "winding")
            or self.winding is None
            # or self.winding.conductor is None
        ):
            return list()
        return gen_name(self.winding.qs)
    from ....Functions.Geometry.transform_hole_surf import transform_hole_surf
    from ....Functions.labels import NOTCH_LAB, YSNR_LAB, YSNL_LAB
    from ....Classes.NotchEvenDist import NotchEvenDist
    from ....Functions.Geometry.merge_notch_list import merge_notch_list
    from ....Classes.Segment import Segment
    from ....Classes.SurfLine import SurfLine
    from ....Functions.labels import DRAW_PROP_LAB, BOUNDARY_PROP_LAB

    from numpy import pi, exp


    def get_notches_surf(self, sym):
        """Return the list of surfaces for notches

        Parameters
        ----------
        self : Lamination
            A Lamination object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Return
        ------
        surf_list : list
            list of surfaces needed for the notches
        """

        if self.notch is None:
            self.notch = list()

        # Get all the notch on the bore radius
        notch_list = [notch for notch in self.notch if notch.notch_shape.is_bore]
        if len(notch_list) == 0:
            return list()

        surf_list = list()
        for ii, notch in enumerate(notch_list):
            # Method used for symetry (for now) so only NotchEvenDist
            assert isinstance(notch, NotchEvenDist)
            if notch.has_key():
                continue  # Key surface overlap closing surface
            # Get the original surface
            Nsurf = notch.notch_shape.get_surface()
            Nsurf.label = self.get_label() + "_" + NOTCH_LAB + "_R" + str(ii) + "-T0-S0"
            Nsurf.rotate(angle=notch.alpha)
            # Label definition
            BC_prop_right = self.get_label() + "_" + YSNR_LAB
            BC_prop_left = self.get_label() + "_" + YSNL_LAB
            # Generate all the surfaces (handle cut on sym axis)
            surf_list.extend(
                transform_hole_surf(
                    hole_surf_list=[Nsurf],
                    Zh=notch.notch_shape.Zs,
                    sym=sym,
                    alpha=0,
                    delta=0,
                    is_split=True,
                    BC_prop_right=BC_prop_right,
                    BC_prop_left=BC_prop_left,
                )
            )

        return surf_list
    # -*- coding: utf-8 -*-

    from ....Methods import NotImplementedYetError


    def get_polar_eq(self):
        """Returns a polar equivalent of the lamination

        Parameters
        ----------
        self : Lamination
            Lamination object

        Returns
        -------
        polar_eq: Lamination
            The polar equivalent of the lamination
        """

        raise NotImplementedYetError("get_polar_eq available only for LamSlotWind for now")

        # A lamination object is already polar (plain cylinder)
        # return type(self)(init_dict=self.as_dict())
    # -*- coding: utf-8 -*-


    def get_Rbo(self):
        """Return the bore lamination radius

        Parameters
        ----------
        self : Lamination
            A Lamination object

        Returns
        -------
        Rbo: float
            The lamination bore radius [m]

        """

        if self.is_internal:
            return self.Rext
        else:
            return self.Rint
