    from ...Classes.Lamination import Lamination
    from ...Classes.Circle import Circle

    from ...Functions.FEMM.draw_FEMM_lamination import draw_FEMM_lamination
    from ...Functions.FEMM.draw_FEMM_surfaces import draw_FEMM_surfaces
    from ...Functions.FEMM.comp_FEMM_dict import comp_FEMM_dict
    from ...Functions.FEMM.get_sliding_band import get_sliding_band
    from ...Functions.FEMM.get_airgap_surface import get_airgap_surface
    from ...Functions.labels import NO_MESH_LAB


    def draw_FEMM(
        femm,
        output,
        is_mmfr,
        is_mmfs,
        sym,
        is_antiper,
        type_calc_leakage,
        is_remove_ventS=False,
        is_remove_ventR=False,
        is_remove_slotS=False,
        is_remove_slotR=False,
        type_BH_stator=0,
        type_BH_rotor=0,
        kgeo_fineness=1,
        kmesh_fineness=1,
        user_FEMM_dict={},
        path_save="FEMM_model.fem",
        is_sliding_band=True,
        transform_list=[],
        rotor_dxf=None,
        stator_dxf=None,
        is_fast_draw=False,
        T_mag=20,
    ):
        """Draws and assigns the property of the machine in FEMM

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        output : Output
            Output object
        is_mmfr : bool
            1 to compute the rotor magnetomotive force / rotor magnetic field
        is_mmfs : bool
            1 to compute the stator magnetomotive force/stator magnetic field
        sym : int
            the symmetry applied on the stator and the rotor (take into account antiperiodicity)
        is_antiper: bool
            To apply antiperiodicity boundary conditions
        type_calc_leakage : int
            0 no leakage calculation, 1 calculation using single slot
        is_remove_ventS : bool
            True to remove the ventilation ducts on stator in FEMM (Default value = False)
        is_remove_ventR : bool
            True to remove the ventilation ducts on rotor in FEMM (Default value = False)
        is_remove_slotS : bool
            True to solve without slot effect on the Stator (Default value = False)
        is_remove_slotR : bool
            True to solve without slot effect on the Rotor (Default value = False)
        type_BH_stator: int
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        type_BH_rotor: bool
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        kgeo_fineness : float
            global coefficient to adjust geometry fineness
            in FEMM (1: default ; > 1: finner ; < 1: less fine)
        kmesh_fineness : float
            global coefficient to adjust mesh fineness
            in FEMM (1: default ; > 1: finner ; < 1: less fine)
        user_FEMM_dict : dict
            To enforce parameters in the FEMM_dict
        path_save : str
            Path to save resulting fem file
        is_sliding_band : bool
            True to use sliding band else use airgap surface
        transform_list : list
            List of transfromation to apply on the surfaces
        rotor_dxf : DXFImport
            To use a dxf version of the rotor instead of build_geometry
        stator_dxf : DXFImport
            To use a dxf version of the stator instead of build_geometry
        is_fast_draw : bool
            True to use lamination symetry to accelerate the drawing of the machine
        T_mag: float
            Permanent magnet temperature [deg Celsius]

        Returns
        -------
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM (including circuits and materials)
        """

        if transform_list not in [None, list()] and is_fast_draw:
            is_fast_draw = False
            output.get_logger().debug("Removing fast_draw for transform_list in FEMM")

        # Initialization from output for readibility
        Is = output.elec.Is  # Stator currents waveforms
        Ir = output.elec.Ir  # Rotor currents waveforms
        machine = output.simu.machine

        # Computing parameter (element size, arcspan...) needed to define the simulation
        FEMM_dict = comp_FEMM_dict(
            machine,
            kgeo_fineness,
            kmesh_fineness,
            T_mag,
            type_calc_leakage,
            sym,
        )
        # Overwrite some values if needed
        for key, val in user_FEMM_dict.items():
            for key1, val1 in val.items():
                if isinstance(val1, dict):
                    FEMM_dict[key][key1].update(val1)
                else:
                    FEMM_dict[key][key1] = val1

        # The package must be initialized with the openfemm command.
        try:
            femm.openfemm(1)  # 1 == open in background, 0 == open normally
        except Exception as e:
            raise FEMMError(
                "Unable to open FEMM, please check that FEMM is correctly installed\n"
                + str(e)
            )

        # We need to create a new Magnetostatics document to work on.
        femm.newdocument(0)

        # Minimize the main window for faster geometry creation.
        # femm.main_minimize()

        # defining the problem
        femm.mi_probdef(
            0, "meters", FEMM_dict["simu"]["pbtype"], FEMM_dict["simu"]["precision"]
        )

        # Modifiy the machine to match the conditions
        machine_edit = machine.copy()
        if is_remove_slotR:  # Remove all slots on the rotor
            lam_dict = machine_edit.rotor.as_dict()
            machine_edit.rotor = Lamination(init_dict=lam_dict)
        if is_remove_slotS:  # Remove all slots on the stator
            lam_dict = machine_edit.stator.as_dict()
            machine_edit.stator = Lamination(init_dict=lam_dict)
        # Remove ventilations
        if is_remove_ventR:
            for lam in machine_edit.get_lam_list(is_int_to_ext=True):
                if not lam.is_stator:
                    lam.axial_vent = list()
        if is_remove_ventS:
            for lam in machine_edit.get_lam_list(is_int_to_ext=True):
                if lam.is_stator:
                    lam.axial_vent = list()

        # Lamination list organized from interior to exterior
        lam_list = machine_edit.get_lam_list(is_int_to_ext=True)

        # Init Boundary condition dict (will be filled while drawing Surface/Lines)
        BC_dict = {"sym": sym, "is_antiper": is_antiper}

        # Draw all the laminations
        for lam in lam_list:
            if lam.is_stator:
                lam_dxf = stator_dxf
            else:
                lam_dxf = rotor_dxf
            FEMM_dict = draw_FEMM_lamination(
                machine,
                lam,
                sym,
                femm,
                FEMM_dict,
                transform_list,
                lam_dxf,
                BC_dict,
                Is,
                Ir,
                is_mmfs,
                is_mmfr,
                type_BH_stator,
                type_BH_rotor,
                is_fast_draw,
            )

        # List of the Non lamination related surfaces
        other_surf_list = list()

        # Adding no_mesh for shaft if needed
        if lam_list[0].Rint > 0 and sym == 1:
            label_int = lam_list[0].get_label()
            other_surf_list.append(
                Circle(
                    point_ref=0,
                    radius=lam_list[0].Rint,
                    label=label_int + "_" + NO_MESH_LAB,
                )
            )

        # Adding the Airgap surface
        for ii in range(len(lam_list) - 1):
            if is_sliding_band:
                other_surf_list.extend(
                    get_sliding_band(
                        sym=sym, lam_int=lam_list[ii], lam_ext=lam_list[ii + 1]
                    )
                )
            else:
                surf_list_ag, point_ref_ag = get_airgap_surface(
                    lam_int=lam_list[ii],
                    lam_ext=lam_list[ii + 1],
                    sym=sym,
                )
                other_surf_list.extend(surf_list_ag)
                # FEMM_dict["point_ref_ag"] = point_ref_ag Unused

        # Draw the surfaces not related to lamination
        draw_FEMM_surfaces(
            femm,
            machine,
            other_surf_list,
            FEMM_dict,
            BC_dict,
            Is,
            Ir,
            is_mmfs,
            is_mmfr,
            type_BH_stator,
            type_BH_rotor,
        )

        # Define simulation parameters
        # femm.mi_zoomnatural()  # Zoom out
        femm.mi_probdef(
            FEMM_dict["simu"]["freqpb"],
            "meters",
            FEMM_dict["simu"]["pbtype"],
            FEMM_dict["simu"]["precision"],
            FEMM_dict["simu"]["Lfemm"],
            FEMM_dict["simu"]["minangle"],
            FEMM_dict["simu"]["acsolver"],
        )
        femm.mi_smartmesh(FEMM_dict["mesh"]["smart_mesh"])
        if path_save is not None:
            output.get_logger().debug("Saving FEMM file at: " + path_save)
            femm.mi_saveas(path_save)  # Save
            FEMM_dict["path_save"] = path_save
            # femm.mi_close()

        return FEMM_dict


    class FEMMError(Exception):
        """Raised when FEMM is not possible to run"""

        pass
    from ...Functions.FEMM.draw_FEMM_surfaces import draw_FEMM_surfaces


    def draw_FEMM_lamination(
        machine,
        lam,
        sym,
        femm,
        FEMM_dict,
        transform_list,
        lam_dxf,
        BC_dict,
        Is,
        Ir,
        is_mmfs=True,
        is_mmfr=True,
        type_BH_stator=0,
        type_BH_rotor=0,
        is_fast_draw=False,
    ):
        """Draw a Lamination in FEMM

        Parameters
        ----------
        machine : Machine
            Machine object to draw
        lam : Lamination
            Lamination object to draw
        sym : int
            the symmetry applied on the stator and the rotor (take into account antiperiodicity)
        femm : FEMMHandler
            client to send command to a FEMM instance
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        transform_list : list
            List of transfromation to apply on the surfaces
        lam_dxf : DXFImport
            To use a dxf version of the Lamination instead of build_geometry
        BC_dict : dict
            Boundary condition dict ([line label] = BC name)
        Is : ndarray
            Stator current matrix [A]
        Ir : ndarray
            Rotor current matrix [A]
        is_mmfs : bool
            1 to compute the stator magnetomotive force/stator magnetic field
        is_mmfr : bool
            1 to compute the rotor magnetomotive force / rotor magnetic field
        type_BH_stator: int
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        type_BH_rotor: int
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        is_fast_draw: bool
            True to draw the lamination using the highest periodicity
        Returns
        -------
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        """

        # Adding lamination surfaces (or import from DXF)
        if lam_dxf is not None:
            femm.mi_readdxf(lam_dxf.file_path)
            surf_list = lam_dxf.get_surfaces()

            sym_draw = sym
            is_draw = True
            type_set_BC = 0
            type_assign = 0
        else:
            # Drawing with smallest periodicities of the lamination depending on is_fast_draw
            if is_fast_draw:
                # Getting the periodicity of the lamination
                sym_draw, is_antiper_a = lam.comp_periodicity_geo()

                if is_antiper_a:
                    sym_draw *= 2

                surf_list = lam.build_geometry(sym=sym_draw, is_circular_radius=True)
                is_draw = False
                type_set_BC = 1
                # Disabling the assign on the build_geometry with sym_draw (done later on build_geometry with sym)
                type_assign = 2
            else:
                sym_draw = sym
                surf_list = lam.build_geometry(sym=sym, is_circular_radius=True)
                is_draw = True
                type_set_BC = 0
                type_assign = 0

        # Applying user defined modifications
        for transform in transform_list:
            for surf in surf_list:
                if transform["label"] in surf.label and transform["type"] == "rotate":
                    surf.rotate(transform["value"])
                elif transform["label"] in surf.label and transform["type"] == "translate":
                    surf.translate(transform["value"])

        # Draw all the lamination related surfaces with/without assigning the surfaces
        FEMM_dict = draw_FEMM_surfaces(
            femm,
            machine,
            surf_list,
            FEMM_dict,
            BC_dict,
            Is,
            Ir,
            is_mmfs,
            is_mmfr,
            type_BH_stator,
            type_BH_rotor,
            type_assign=type_assign,
            type_set_BC=type_set_BC,
        )

        # Duplicate periodic parts if sym_draw > sym
        if sym != sym_draw:
            femm.mi_seteditmode("group")
            lam_label = lam.get_label()
            for val in FEMM_dict["groups"]["lam_group_list"][lam_label]:
                femm.mi_selectgroup(val)
            Ncopy = int(round(sym_draw / sym))
            femm.mi_copyrotate(0, 0, 360 / sym / Ncopy, Ncopy - 1)

        # BC + Assigning surface with the machine symetry instead of the lam symetry
        if is_fast_draw:
            surf_list_2 = lam.build_geometry(sym=sym, is_circular_radius=True)

            FEMM_dict = draw_FEMM_surfaces(
                femm,
                machine,
                surf_list_2,
                FEMM_dict,
                BC_dict,
                Is,
                Ir,
                is_mmfs,
                is_mmfr,
                type_BH_stator,
                type_BH_rotor,
                type_assign=1,
                type_set_BC=0,
                is_draw=is_draw,
            )

        # Apply BC for DXF import
        if lam_dxf is not None:
            for BC in lam_dxf.BC_list:
                if BC[1] is True:  # Select Arc
                    femm.mi_selectarcsegment(BC[0].real, BC[0].imag)
                    femm.mi_setarcsegmentprop(
                        FEMM_dict["mesh"]["arcspan"], BC[2], False, None
                    )
                else:  # Select Line
                    femm.mi_selectsegment(BC[0].real, BC[0].imag)
                    femm.mi_setsegmentprop(BC[2], None, None, False, None)
                femm.mi_clearselected()

        return FEMM_dict
    from ...Functions.FEMM import is_eddies
    from ...Functions.FEMM.create_FEMM_materials import create_FEMM_materials
    from ...Functions.FEMM.assign_FEMM_surface import assign_FEMM_surface
    from ...Functions.labels import (
        decode_label,
        get_obj_from_label,
        WIND_LAB,
        HOLEM_LAB,
        MAG_LAB,
        BAR_LAB,
    )


    def draw_FEMM_surfaces(
        femm,
        machine,
        surf_list,
        FEMM_dict,
        BC_dict,
        Is,
        Ir,
        is_mmfs,
        is_mmfr,
        type_BH_stator,
        type_BH_rotor,
        type_assign=0,
        type_set_BC=0,
        is_draw=True,
    ):
        """Draw a list of surfaces in FEMM

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        machine : Machine
            Machine object to draw
        surf_list : list
            List of surfaces to draw
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        BC_dict : dict
            Boundary condition dict ([line label] = BC name)
        Is : ndarray
            Stator current matrix [A]
        Ir : ndarray
            Rotor current matrix [A]
        is_mmfs : bool
            1 to compute the stator magnetomotive force/stator magnetic field
        is_mmfr : bool
            1 to compute the rotor magnetomotive force / rotor magnetic field
        type_BH_stator: int
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        type_BH_rotor: int
            2 Infinite permeability, 1 to use linear B(H) curve according to mur_lin, 0 to use the B(H) curve
        type_assign : int
            2 to assign all but WIND and MAG, 1 to assign WIND and MAG and 0 to assign all
        type_set_BC : bool
            1 to set BC of the yoke only, 0 to set all
        is_draw : bool
            1 to draw the list of surfaces given
        Returns
        -------
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        """
        # Creation of all the materials and circuit in FEMM
        prop_dict, FEMM_dict = create_FEMM_materials(
            femm,
            machine,
            surf_list,
            FEMM_dict,
            Is,
            Ir,
            is_mmfs,
            is_mmfr,
            type_BH_stator,
            type_BH_rotor,
            is_eddies,
            j_t0=0,
        )

        # Draw and assign all the surfaces of the machine
        for surf in surf_list:
            label = surf.label

            # Get the correct element size and group according to the label
            surf.draw_FEMM(
                femm=femm,
                nodeprop="None",
                maxseg=FEMM_dict["mesh"]["arcspan"],  # max span of arc element in degrees
                FEMM_dict=FEMM_dict,
                hide=False,
                BC_dict=BC_dict,
                is_draw=is_draw,
                type_set_BC=type_set_BC,
            )

            # Detecting if the property assigned is related to the magnet or the winding
            label_dict = decode_label(label)

            is_mag_wind_lab = (
                WIND_LAB in label_dict["surf_type"]
                or BAR_LAB in label_dict["surf_type"]
                or HOLEM_LAB in label_dict["surf_type"]
                or MAG_LAB in label_dict["surf_type"]
            )

            if (
                type_assign == 0
                or (type_assign == 1 and is_mag_wind_lab)
                or (type_assign == 2 and not is_mag_wind_lab)
            ):
                assign_FEMM_surface(femm, surf, prop_dict[label], FEMM_dict, machine)

        return FEMM_dict
    # -*- coding: utf-8 -*-
    from numpy import exp, pi

    from ...Classes.SurfLine import SurfLine
    from ...Classes.Segment import Segment
    from ...Functions.labels import (
        NO_LAM_LAB,
        AIRGAP_LAB,
        AS_BR_LAB,
        AS_BL_LAB,
        BOUNDARY_PROP_LAB,
    )


    def get_airgap_surface(lam_int, lam_ext, sym=1):
        """Returns a list of surface in the airgap without sliding band surface

        Parameters
        ----------
        lam_int:
            Internal lamination
        lam_ext:
            External lamination

        Returns
        -------
        surf_list: list
            List of surface in the airgap without sliding band surface
        point_ref: complex
            Airgap point ref
        """

        surf_list = list()

        Rgap_mec_int = lam_int.comp_radius_mec()
        Rgap_mec_ext = lam_ext.comp_radius_mec()
        Wgap_mec = Rgap_mec_ext - Rgap_mec_int

        point_ref = (Rgap_mec_int + Wgap_mec / 2) * exp(1j * pi / sym / 2)

        if sym == 1:
            line_list = list()
        else:
            Z1 = lam_int.get_Rbo()
            Z2 = lam_ext.get_Rbo()

            Z1_bis = Z1 * exp(1j * 2 * pi / sym)
            Z2_bis = Z2 * exp(1j * 2 * pi / sym)

            line_list = [
                Segment(Z1, Z2, prop_dict={BOUNDARY_PROP_LAB: AS_BR_LAB}),
                Segment(Z1_bis, Z2_bis, prop_dict={BOUNDARY_PROP_LAB: AS_BL_LAB}),
            ]

        # Middle
        surf_list.append(
            SurfLine(
                line_list=line_list,
                point_ref=point_ref,
                label=NO_LAM_LAB + "_" + AIRGAP_LAB,
            )
        )

        return surf_list, point_ref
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
