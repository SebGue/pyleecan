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
