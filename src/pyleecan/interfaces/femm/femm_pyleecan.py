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
