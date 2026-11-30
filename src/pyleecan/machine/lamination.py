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
