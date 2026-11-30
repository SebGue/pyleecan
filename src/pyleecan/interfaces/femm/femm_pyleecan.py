    from ...Functions.FEMM.create_FEMM_boundary_conditions import (
        create_FEMM_boundary_conditions,
    )


    def get_FEMM_BC_propname(femm, line_label, BC_dict):
        """Get/create the Boundary coundition corresponding the line

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        line_label : str
            BOUNDARY_PROP_LAB of the line
        BC_dict : dict
            Boundary condition dict ([line label] = BC name)

        Returns
        -------
        propname : str
            Name of the property to set
        """

        if line_label not in BC_dict:
            create_FEMM_boundary_conditions(femm, line_label, BC_dict)
        return BC_dict[line_label]
    # -*- coding: utf-8 -*-
    from ..labels import (
        AIRGAP_LAB,
        BAR_LAB,
        LAM_LAB,
        MAG_LAB,
        STATOR_LAB,
        ROTOR_LAB,
        BORE_LAB,
        NO_MESH_LAB,
        SLID_LAB,
        VENT_LAB,
        KEY_LAB,
        HOLEM_LAB,
        HOLEV_LAB,
        WIND_LAB,
        NOTCH_LAB,
        SOP_LAB,
        WEDGE_LAB,
    )


    def get_mesh_param(label_dict, FEMM_dict):
        """Returns main mesh parameters corresponding to a surface label
        Parameters
        ----------
        label_dict : str
            Decoded label of the surface to assign
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        Returns
        -------
        mesh_dict : dict
            dictionary containing the main mesh parameters of the surface
        """

        mesh_dict = dict()

        # Default automesh except airgap
        mesh_dict["automesh"] = FEMM_dict["mesh"]["automesh"]
        # Get the mesh sizes related to the lamination label
        if label_dict["lam_label"] != "None":
            lam_mesh_dict = FEMM_dict["mesh"][label_dict["lam_label"]]
        else:
            lam_mesh_dict = None
        maxelementsize = FEMM_dict["mesh"]["maxelementsize"]
        meshsize_air = FEMM_dict["mesh"]["meshsize_air"]

        # Lamination
        if LAM_LAB in label_dict["surf_type"]:
            if BORE_LAB in label_dict["surf_type"]:
                mesh_dict["element_size"] = FEMM_dict["mesh"]["elementsize_airgap"]
                mesh_dict["meshsize"] = FEMM_dict["mesh"]["meshsize_airgap"]
            else:  # Yoke or other lines
                mesh_dict["element_size"] = lam_mesh_dict["elementsize_yoke"]
                mesh_dict["meshsize"] = lam_mesh_dict["meshsize_yoke"]
            if STATOR_LAB in label_dict["lam_type"]:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SC"]
            elif ROTOR_LAB in label_dict["lam_type"]:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RC"]
        # Ventilation
        elif VENT_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = maxelementsize
            mesh_dict["meshsize"] = meshsize_air
            if STATOR_LAB in label_dict["lam_type"]:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SV"]
            else:  # if the Ventilation is on the Rotor
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RV"]
        # Hole Air zone
        elif HOLEV_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = maxelementsize
            mesh_dict["meshsize"] = meshsize_air
            if STATOR_LAB in label_dict["lam_type"]:  # if the Hole is on the Stator
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SH"]
            else:  # if the Hole is on the Rotor
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RH"]
        # Magnet or HoleMagnet
        elif HOLEM_LAB in label_dict["surf_type"] or MAG_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_magnet"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_magnet"]
            if STATOR_LAB in label_dict["lam_type"]:  # if the Magnet is on the Stator
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SM"]
            else:  # if the Magnet is on the Rotor
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RM"]
        # Winding or Bar
        elif WIND_LAB in label_dict["surf_type"] or BAR_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_slot"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_slot"]
            if STATOR_LAB in label_dict["lam_type"]:  # if the winding is on the Stator
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SW"]
            else:  # if the winding is on the Rotor
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RW"]
        # Slot opening
        elif SOP_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_slot"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_slot"]
            if STATOR_LAB in label_dict["lam_type"]:  # if the opening is on the Stator
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SSI"]
            else:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RSI"]
        # Slot Notches
        elif NOTCH_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_slot"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_slot"]
            if STATOR_LAB in label_dict["lam_type"]:  # if the notch is on the Stator
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SN"]
            else:  # if the notch is on the Rotor
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RN"]
        # Slot Wedges
        elif WEDGE_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_slot"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_slot"]
            if STATOR_LAB in label_dict["lam_type"]:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SWE"]
            else:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RWE"]
        # Notches Keys
        elif KEY_LAB in label_dict["surf_type"]:
            mesh_dict["element_size"] = lam_mesh_dict["elementsize_key"]
            mesh_dict["meshsize"] = lam_mesh_dict["meshsize_key"]
            if STATOR_LAB in label_dict["lam_type"]:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SK"]
            else:
                mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RK"]
        # Sliding Band / Airgap
        elif SLID_LAB in label_dict["surf_type"] or AIRGAP_LAB in label_dict["surf_type"]:
            mesh_dict["automesh"] = FEMM_dict["mesh"]["automesh_airgap"]
            mesh_dict["element_size"] = FEMM_dict["mesh"]["elementsize_airgap"]
            mesh_dict["meshsize"] = FEMM_dict["mesh"]["meshsize_airgap"]
            mesh_dict["group"] = FEMM_dict["groups"]["GROUP_AG"]
        elif NO_MESH_LAB in label_dict["surf_type"]:
            mesh_dict["automesh"] = 0
            mesh_dict["element_size"] = 0
            mesh_dict["meshsize"] = 0
            mesh_dict["group"] = FEMM_dict["groups"]["GROUP_AG"]
        elif STATOR_LAB in label_dict["lam_type"]:
            # if label don't belong to any of the other groups
            mesh_dict["element_size"] = maxelementsize
            mesh_dict["group"] = FEMM_dict["groups"]["GROUP_SC"]
        elif ROTOR_LAB in label_dict["lam_type"]:
            # if label don't belong to any of the other groups
            mesh_dict["element_size"] = maxelementsize
            mesh_dict["group"] = FEMM_dict["groups"]["GROUP_RC"]
        else:
            raise Exception(
                "Error while assigning surfaces in FEMM: Unknown label "
                + label_dict["full"]
            )
        return mesh_dict
    # -*- coding: utf-8 -*-
    from numpy import exp, pi

    from ...Classes.Arc1 import Arc1
    from ...Classes.Circle import Circle
    from ...Classes.Segment import Segment
    from ...Classes.SurfLine import SurfLine
    from ...Functions.labels import (
        SLID_LAB,
        NO_MESH_LAB,
        NO_LAM_LAB,
        BOUNDARY_PROP_LAB,
        SBS_TR_LAB,
        SBS_TL_LAB,
        SBS_BR_LAB,
        SBS_BL_LAB,
        SBR_B_LAB,
        SBR_T_LAB,
    )


    def get_sliding_band(sym, lam_int, lam_ext):
        """Returns  a list of surface in the airgap including the sliding band surface

        Parameters
        ----------
        sym: int
            Symmetry factor (1= full machine, 2= half of the machine...)
        Rgap_mec_int: float
            Internal lamination mechanic radius
        Rgap_mec_ext: float
            External lamination mechanic radius

        Returns
        -------
        surf_list: list
            List of surface in the airgap including the sliding band surface
        """

        Rgap_mec_int, Rgap_mec_ext = lam_int.comp_radius_mec(), lam_ext.comp_radius_mec()
        Rgap_0_int, Rgap_0_ext = _get_radius_boundary(sym, lam_int, lam_ext)
        Wgap_mec = Rgap_mec_ext - Rgap_mec_int
        W_sb = Wgap_mec / 3  # Width sliding band
        surf_list = list()
        label_int = lam_int.get_label()
        label_ext = lam_ext.get_label()

        if sym == 1:  # Complete machine
            # Bottom sliding band
            surf_list.append(
                Circle(
                    center=0,
                    radius=Rgap_mec_int + W_sb,
                    label=label_int + "_" + SLID_LAB,
                    point_ref=(Rgap_mec_int + W_sb / 2) * exp(1j * pi / 2),
                    prop_dict={BOUNDARY_PROP_LAB: SBR_B_LAB},  # Bottom Radius
                )
            )
            # Top sliding band
            surf_list.append(
                Circle(
                    center=0,
                    radius=Rgap_mec_int + 2 * W_sb,
                    label=label_ext + "_" + SLID_LAB,
                    point_ref=(Rgap_mec_ext - W_sb / 2) * exp(1j * pi / 2),
                    prop_dict={BOUNDARY_PROP_LAB: SBR_T_LAB},  # Top Radius
                )
            )
            # Middle
            surf_list.append(
                SurfLine(
                    line_list=[],
                    point_ref=(Rgap_mec_int + W_sb * 3 / 2) * exp(1j * pi / 2),
                    label=NO_LAM_LAB + "_" + NO_MESH_LAB,
                )
            )
        else:  # Symmetry
            # Bottom line
            if hasattr(lam_int, "slot") and lam_int.slot.is_full_pitch_active():
                # Cylinder magnet/winding => limit is mec airgap
                Z1 = Rgap_mec_int
            else:
                Z1 = Rgap_0_int
            Z2 = Rgap_mec_int + W_sb
            Z3 = Z2 * exp(1j * 2 * pi / sym)
            Z4 = Z1 * exp(1j * 2 * pi / sym)
            airgap_lines = list()
            airgap_lines.append(  # Bottom Right side
                Segment(begin=Z1, end=Z2, prop_dict={BOUNDARY_PROP_LAB: SBS_BR_LAB})
            )
            airgap_lines.append(
                Arc1(
                    begin=Z2,
                    end=Z3,
                    radius=Rgap_mec_int + W_sb,  # Bottom Radius
                    prop_dict={BOUNDARY_PROP_LAB: SBR_B_LAB},
                )
            )
            airgap_lines.append(  # Bottom Left side
                Segment(begin=Z3, end=Z4, prop_dict={BOUNDARY_PROP_LAB: SBS_BL_LAB})
            )
            surf_list.append(
                SurfLine(
                    line_list=airgap_lines,
                    point_ref=(Z2 - W_sb / 2) * exp(1j * pi / sym),
                    label=label_int + "_" + SLID_LAB,
                )
            )
            # Top line
            if hasattr(lam_ext, "slot") and lam_ext.slot.is_full_pitch_active():
                # Cylinder magnet/winding => limit is mec airgap
                Z5 = Rgap_mec_ext
            else:
                Z5 = Rgap_0_ext
            Z6 = Rgap_mec_ext - W_sb
            Z7 = Z6 * exp(1j * 2 * pi / sym)
            Z8 = Z5 * exp(1j * 2 * pi / sym)
            airgap_lines = list()
            airgap_lines.append(  # Top Right Side
                Segment(begin=Z5, end=Z6, prop_dict={BOUNDARY_PROP_LAB: SBS_TR_LAB})
            )
            airgap_lines.append(
                Arc1(  # Top Radius
                    begin=Z6,
                    end=Z7,
                    radius=Rgap_mec_ext - W_sb,
                    prop_dict={BOUNDARY_PROP_LAB: SBR_T_LAB},
                )
            )
            airgap_lines.append(  # Top Left Side
                Segment(begin=Z7, end=Z8, prop_dict={BOUNDARY_PROP_LAB: SBS_TL_LAB})
            )
            surf_list.append(
                SurfLine(
                    line_list=airgap_lines,
                    point_ref=(Z6 + W_sb / 2) * exp(1j * pi / sym),
                    label=label_ext + "_" + SLID_LAB,
                )
            )

        return surf_list


    def _get_radius_boundary(sym, lam_int, lam_ext):
        """Returns the radii of the laminations on the x axis

        Parameters
        ----------
        lam_int: LamSlot
            Lamination on the internal side
        lam_ext: LamSlot
            Lamination on the external side

        Returns
        -------
        Rint, Rext: float
            Radii of the laminantions on the x axis
        """
        # No bore => is_circular_radius make sure Rbo is Ok even
        # with notch on Ox
        if lam_int.bore is None and not lam_int.has_key():
            Rint = lam_int.get_Rbo()
        elif lam_int.has_key():
            Rint = None
            for notch in lam_int.notch:
                # get_key_Ox_radius return None if no intersection
                # Only one set can intersect with Ox
                if notch.has_key() and Rint is None:
                    Rint = notch.get_key_Ox_radius()
            # No key on Ox => Rbo (if notches, closing surface is added)
            if Rint is None:
                Rint = lam_int.get_Rbo()
        else:
            # With bore shape even with notches, we compute the first point coordinate
            bore_list = lam_int.build_radius_lines(sym=sym, is_bore=True)
            Rint = abs(bore_list[0].get_begin())

        # Same for external lamination
        if lam_ext.bore is None and not lam_ext.has_key():
            Rext = lam_ext.get_Rbo()
        elif lam_ext.has_key():
            Rext = None
            for notch in lam_ext.notch:
                # get_key_Ox_radius return None if no intersection
                # Only one set can intersect with Ox
                if notch.has_key() and Rext is None:
                    Rext = notch.get_key_Ox_radius()
            # No key on Ox => Rbo (if notches, closing surface is added)
            if Rext is None:
                Rext = lam_ext.get_Rbo()
        else:
            bore_list = lam_ext.build_radius_lines(sym=sym, is_bore=True)
            Rext = abs(bore_list[0].get_begin())

        return Rint, Rext
    # -*- coding: utf-8 -*-


    def set_FEMM_circuit_prop(femm, circuits, Clabel, I=None):
        """Create or update the property of a circuit

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        circuits: list
            list the name of all circuits
        Clabel: str
            the label of the circuit surface
        q_id : int
            Index of the phase
        I : ndarray
            Lamination currents for given time step and for all phases [qs,1]

        Returns
        -------
        circuits : list
            list the name of the circuits in FEMM

        """

        # Find phase index of current surface label
        q_id = int(Clabel[5:])

        if Clabel not in circuits:
            # Create new circuit
            femm.mi_addcircprop(Clabel, 0, 1)
            circuits.append(Clabel)

        # Update circuit
        if I is not None:
            femm.mi_modifycircprop(Clabel, 1, I[q_id])
        else:
            femm.mi_modifycircprop(Clabel, 1, 0)

        return circuits
