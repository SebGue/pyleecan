    # -*- coding: utf-8 -*-
    from numpy import pi

    from ....Classes.Winding import Winding
    from ....Methods import NotImplementedYetError
    from ....Classes.LamSlot import LamSlot


    def build_geometry(self, sym=1, alpha=0, delta=0, is_circular_radius=False):
        """Build the geometry of the LamSlotMulti with winding in slots

        Parameters
        ----------
        self : LamSlotMultiWind
            A LamSlotMultiWind object
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the lamination

        """

        # getting the Lamination surface
        surf_lam = LamSlot.build_geometry(
            self, sym=sym, alpha=alpha, delta=delta, is_circular_radius=is_circular_radius
        )

        # getting the winding surface
        surf_list = list()
        if self.slot_list is not None and self.slot_list[0].Zs != 0:
            if self.is_stator:
                st = "Stator"
            else:
                st = "Rotor"
            # getting angle between Slot
            angle = self.alpha
            # getting Nrad and Ntan
            if self.winding is None or self.winding.conductor is None:
                Nrad, Ntan = 1, 1
                surf_Wind = list()
            else:
                try:
                    Nrad, Ntan = self.winding.get_dim_wind()
                except Exception:
                    Nrad, Ntan = 1, 1

                for ii in range(int(len(angle) / sym)):  # for each slot
                    # get the winding surface
                    surf_Wind = self.slot_list[ii].build_geometry_active(
                        Nrad=Nrad,
                        Ntan=Ntan,
                        alpha=alpha,
                        delta=delta,
                    )

                    # for each part of the winding surface in the slot
                    for surf in surf_Wind:
                        new_surf = type(surf)(init_dict=surf.as_dict())
                        # changing the slot reference number
                        new_surf.label = surf.label[:-1] + str(ii)
                        new_surf.rotate(angle[ii])
                        surf_list.append(new_surf)

        surf_list = surf_lam + surf_list

        return surf_list
    from ....Functions.Load.import_class import import_class


    def comp_angle_d_axis(self, is_plot=False):
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis

        Parameters
        ----------
        self : LamSlotWind
            A LamSlotWind object
        is_plot : bool
            True to plot d axis position regarding unit mmf

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        # Call method of LamSlotWind
        LamSlotWind = import_class("pyleecan.Classes", "LamSlotWind")

        d_angle = LamSlotWind.comp_angle_d_axis(self, is_plot=is_plot)

        return d_angle
    from ....Functions.Load.import_class import import_class


    def comp_mmf_dir(self, current_dir=None, phase_dir=None, is_plot=False):
        """Compute the rotation direction of the fundamental magnetomotive force induced by the winding

        Parameters
        ----------
        self : LamSlotMultiWind
            A LamSlotMultiWind object
        felec : float
            Stator current frequency to consider
        current_dir: int
            Stator current rotation direction +/-1
        phase_dir: int
            Stator winding phasor rotation direction +/-1
        is_plot: bool
            True to plot fft2 of stator MMF

        Returns
        -------
        mmf_dir : int
            -1 or +1
        """

        # Call method of LamSlotWind
        LamSlotWind = import_class("pyleecan.Classes", "LamSlotWind")

        rot_dir = LamSlotWind.comp_mmf_dir(self, current_dir, phase_dir, is_plot)

        return rot_dir
    from ....Functions.Load.import_class import import_class


    def comp_mmf_unit(self, Na, Nt, felec=1, current_dir=None, phase_dir=None):
        """Compute the winding Unit magnetomotive force

        Parameters
        ----------
        self : LamSlotMultiWind
            an LamSlotMultiWind object
        Na : int
            Space discretization for offline computation (otherwise use out.elec.angle)
        Nt : int
            Time discretization for offline computation (otherwise use out.elec.time)
        felec : float
            Stator current frequency to consider
        current_dir: int
            Stator current rotation direction +/-1
        phase_dir: int
            Stator winding phasor rotation direction +/-1

        Returns
        -------
        MMF_U : DataND
            Unit magnetomotive force (Na,Nt)
        WF : DataND
            Winding functions (qs,Na)

        """

        # Call method of LamSlotWind
        LamSlotWind = import_class("pyleecan.Classes", "LamSlotWind")

        MMF_U, WF = LamSlotWind.comp_mmf_unit(
            self, Na=Na, Nt=Nt, felec=felec, current_dir=current_dir, phase_dir=phase_dir
        )

        return MMF_U, WF
