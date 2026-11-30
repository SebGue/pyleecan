    from numpy import angle, pi, floor_divide
    from ...Classes.LamHole import LamHole
    from ...Classes.LamHoleNS import LamHoleNS
    from ...Functions.FEMM.get_mesh_param import get_mesh_param
    from ...Methods import NotImplementedYetError
    from ...Functions.Winding.find_wind_phase_color import get_phase_id
    from ...Functions.labels import (
        decode_label,
        get_obj_from_label,
        WIND_LAB,
        ROTOR_LAB,
        HOLEM_LAB,
        HOLEV_LAB,
        MAG_LAB,
        VENT_LAB,
        BAR_LAB,
    )


    def assign_FEMM_surface(femm, surf, prop, FEMM_dict, machine):
        """Assign the property given in parameter to surface having the label given
        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        surf : Surface
            the surface to assign
        prop : str
            The property to assign in FEMM
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM
        machine : Machine
            Machine to draw

        Returns
        -------
        None

        """

        label = surf.label
        label_dict = decode_label(label)
        mesh_dict = get_mesh_param(label_dict, FEMM_dict)

        group = mesh_dict["group"]

        Clabel = 0  # By default no circuit
        Ntcoil = 0  # By default no circuit
        mag = 0  # By default no magnetization

        # point_ref is None => don't assign the surface
        if surf.point_ref is not None:
            # Select the surface
            point_ref = surf.point_ref
            femm.mi_addblocklabel(point_ref.real, point_ref.imag)
            femm.mi_selectlabel(point_ref.real, point_ref.imag)

            # Get circuit or magnetization properties if needed
            if WIND_LAB in label_dict["surf_type"] or BAR_LAB in label_dict["surf_type"]:
                # If the surface is a winding or a bar => Set circuit
                lam_obj = get_obj_from_label(machine, label_dict=label_dict)
                wind_mat = lam_obj.winding.get_connection_mat(lam_obj.get_Zs())
                Nrad_id = label_dict["R_id"]  # zone radial coordinate
                Ntan_id = label_dict["T_id"]  # zone tangential coordinate
                Zs_id = label_dict["S_id"]  # Zone slot number coordinate
                # Get the phase value in the correct slot zone
                q_id = get_phase_id(wind_mat, Nrad_id, Ntan_id, Zs_id)
                if ROTOR_LAB in label_dict["lam_type"]:  # Winding on the rotor
                    Clabel = "Circr" + str(q_id)
                else:  # winding on the stator
                    Clabel = "Circs" + str(q_id)
                Ntcoil = wind_mat[Nrad_id, Ntan_id, Zs_id, q_id]
            elif HOLEM_LAB in label_dict["surf_type"]:  # LamHole
                mag_obj = get_obj_from_label(machine, label_dict=label_dict)
                # Parallel (default) or Tangential
                if mag_obj.type_magnetization in [1, 3, None]:
                    # calculate pole angle and angle of pole middle
                    T_id = label_dict["T_id"]
                    hole = mag_obj.parent
                    Zh = hole.Zh
                    lam = hole.parent
                    alpha_p = 360 / Zh
                    mag_0 = (
                        floor_divide(angle(point_ref, deg=True), alpha_p) + 0.5
                    ) * alpha_p

                    mag_dict = hole.comp_magnetization_dict()
                    mag = mag_0 + mag_dict["magnet_" + str(T_id)] * 180 / pi

                    # modifiy magnetisation of south poles
                    if isinstance(lam, LamHole):
                        if (label_dict["S_id"] % 2) == 1:
                            mag = mag + 180
                    elif isinstance(lam, LamHoleNS):
                        if hole in lam.hole_south:
                            mag = mag + 180
                    # Modify magnetisation for Tangential
                    if mag_obj.type_magnetization == 3:
                        mag = mag - 90

                    # Assign magnet group
                    nb_mag = machine.rotor.get_magnet_number(sym=machine.rotor.get_Zs())
                    # Compute the number of magnet present on the inferior set
                    nb_mag_layer_inf = 0
                    for nb_set in range(label_dict["R_id"]):
                        nb_mag_layer_inf += len(
                            machine.rotor.get_hole_list()[nb_set].get_magnet_dict()
                        )

                    grp_id = (
                        label_dict["S_id"] * nb_mag + label_dict["T_id"] + nb_mag_layer_inf
                    )
                    group = group[grp_id]

                else:
                    raise NotImplementedYetError(
                        "Only parallele magnetization are available for HoleMagnet found: "
                        + label
                    )
            elif MAG_LAB in label_dict["surf_type"]:  # LamSlotMag
                mag_obj = get_obj_from_label(machine, label_dict=label_dict)

                # type_magnetization: 0 for radial, 1 for parallel, 2 for Hallbach
                if mag_obj.type_magnetization == 0 and (label_dict["S_id"] % 2) == 0:
                    mag = "theta"  # Radial North pole magnet
                elif mag_obj.type_magnetization == 0:
                    mag = "theta + 180"  # Radial South pole magnet
                elif mag_obj.type_magnetization == 1 and (label_dict["S_id"] % 2) == 0:
                    mag = angle(point_ref) * 180 / pi  # Parallel North pole magnet
                elif mag_obj.type_magnetization == 1:
                    mag = angle(point_ref) * 180 / pi + 180  # Parallel South pole magnet
                elif mag_obj.type_magnetization == 2:
                    lam_obj = mag_obj.parent
                    Zs = lam_obj.get_Zs()
                    mag = str(-(Zs / 2 - 1)) + " * theta + 90 "
                elif mag_obj.type_magnetization == 3 and (label_dict["S_id"] % 2) == 0:
                    mag = angle(point_ref) * 180 / pi - 90  # Tangential North pole magnet
                elif mag_obj.type_magnetization == 3:
                    mag = (
                        angle(point_ref) * 180 / pi + 180 - 90
                    )  # Tangential South pole magnet

                # Assign magnet group (assuming one magnet per pole)
                group = group[label_dict["S_id"]]

            elif VENT_LAB in label_dict["surf_type"]:
                vent_obj = get_obj_from_label(machine, label_dict=label_dict)
                prop = "Air"
            elif HOLEV_LAB in label_dict["surf_type"]:
                hole_obj = get_obj_from_label(machine, label_dict=label_dict)
                prop = "Air"

            # Set the surface property
            femm.mi_setblockprop(
                prop,
                mesh_dict["automesh"],
                mesh_dict["meshsize"],
                Clabel,
                mag,
                group,
                Ntcoil,
            )
            femm.mi_clearselected()
    from ...Classes.LamH import LamH
    from ...Classes.LamSlotM import LamSlotM
    from ...Classes.MachineSIPMSM import MachineSIPMSM

    from ...Functions.FEMM import FEMM_GROUPS
    from ...Functions.FEMM import acsolver, pbtype, precision, minangle
    from ...Functions.labels import ROTOR_LAB


    def comp_FEMM_dict(
        machine, Kgeo_fineness, Kmesh_fineness, T_mag, type_calc_leakage=0, sym=1
    ):
        """Compute the parameters needed for FEMM simulations

        Parameters
        ----------
        machine : Machine
            The machine to draw
        Kgeo_fineness : float
            global coefficient to adjust geometry fineness in FEMM
            (1 : default ; > 1 : finner ; < 1 : less fine)
        Kmesh_fineness : float
            global coefficient to adjust mesh fineness in FEMM
            (1 :default ; > 1 : finner ; < 1 : less fine)
        T_mag: float
            Permanent magnet temperature [deg Celsius]
        type_calc_leakage : int
            0 no leakage calculation
            1 calculation using single slot
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        FEMM_dict : dict
            dictionary containing the main parameters of FEMM

        """

        FEMM_dict = dict()
        # Gather the main Simulation/model related parameters
        FEMM_dict["simu"] = dict()
        if type_calc_leakage == 1:
            FEMM_dict["simu"]["is_close_model"] = 1
        else:
            FEMM_dict["simu"]["is_close_model"] = 0
        FEMM_dict["simu"]["acsolver"] = acsolver
        FEMM_dict["simu"]["pbtype"] = pbtype
        FEMM_dict["simu"]["precision"] = precision
        FEMM_dict["simu"]["minangle"] = minangle
        FEMM_dict["simu"]["freqpb"] = 0  # setting 2D magnetostatic problem
        # assign unitary length to calculate torque and flux linkage per meter unit
        FEMM_dict["simu"]["Lfemm"] = 1
        FEMM_dict["simu"]["T_mag"] = T_mag

        # Gather all mesh related parameters
        FEMM_dict["mesh"] = dict()
        FEMM_dict["mesh"]["smart_mesh"] = 0
        FEMM_dict["mesh"]["automesh"] = 0  # 1 to let the solver define the mesh in all
        # regions(except in the airgap), otherwise meshsize_XXX parameters are used
        FEMM_dict["mesh"][
            "automesh_airgap"
        ] = 0  # 1 to let the solver define the mesh in the
        #  airgap, otherwise meshsize_airgap is used
        FEMM_dict["mesh"]["automesh_segments"] = 0  # 1 to let the solver define the mesh
        # points along arcs and segments, otherwise arcspan_XXX and
        # elementsize_XXX are used

        FEMM_dict["mesh"]["maxsegdeg"] = 1  # max angular width of elementary segment along
        # arc discretization(default: 1)
        FEMM_dict["mesh"]["maxelementsize"] = 1  # max length of elementary segment along
        # segment discretization(1 for automatic meshing) "elementsize" in FEMM doc
        FEMM_dict["mesh"]["arcspan"] = (
            1 / Kgeo_fineness
        )  # max span of arc element in degrees

        # Add all mesh size for all Laminations
        for lam in machine.get_lam_list():
            label = lam.get_label()
            # Recompute because machine may has been modified
            Hsy = lam.comp_height_yoke()
            Hs = lam.Rext - lam.Rint
            Hstot = Hs - Hsy  # Works with holes and slot

            # Store all the elements size for the lamination
            FEMM_dict["mesh"][label] = dict()
            if lam.is_stator:
                # stator slot region mesh and segments max element size parameter
                # If Hstot = 0 there is no slot and the region parameter won't be used
                FEMM_dict["mesh"][label]["meshsize_slot"] = (
                    max(Hstot, Hs / 2) / 8 / Kmesh_fineness
                )
                FEMM_dict["mesh"][label]["elementsize_slot"] = (
                    max(Hstot, Hs / 2) / 8 / Kmesh_fineness
                )
                # stator yoke region mesh and segments max element size parameter
                FEMM_dict["mesh"][label]["meshsize_yoke"] = (
                    min(Hsy, Hs / 2) / 4 / Kmesh_fineness
                )
                FEMM_dict["mesh"][label]["elementsize_yoke"] = (
                    min(Hsy, Hs / 2) / 4 / Kmesh_fineness
                )
            else:
                # rotor slot region mesh and segments max element size parameter
                if isinstance(lam, (LamSlotM, LamH)):
                    FEMM_dict["mesh"][label]["meshsize_slot"] = Hsy / 4 / Kmesh_fineness
                    FEMM_dict["mesh"][label]["elementsize_slot"] = Hsy / 4 / Kmesh_fineness
                else:
                    FEMM_dict["mesh"][label]["meshsize_slot"] = Hstot / 8 / Kmesh_fineness
                    FEMM_dict["mesh"][label]["elementsize_slot"] = (
                        Hstot / 8 / Kmesh_fineness
                    )
                # rotor yoke region mesh and segments max element size parameter
                FEMM_dict["mesh"][label]["meshsize_yoke"] = Hsy / 4 / Kmesh_fineness
                FEMM_dict["mesh"][label]["elementsize_yoke"] = Hsy / 4 / Kmesh_fineness
            # Wedge mesh
            FEMM_dict["mesh"][label]["meshsize_wedge"] = Hstot / 20 / Kmesh_fineness
            # key mesh
            if lam.has_key():
                notch = [notch for notch in lam.notch if notch.has_key()][0]
                Hkey = notch.notch_shape.comp_height_active()
                FEMM_dict["mesh"][label]["meshsize_key"] = Hkey / 4 / Kmesh_fineness
                FEMM_dict["mesh"][label]["elementsize_key"] = Hkey / 4 / Kmesh_fineness

            # mesh parameter for stator and rotor slot region
            if type_calc_leakage == 1:
                FEMM_dict["mesh"][label]["meshsize_slot"] = Hstot / 50

            # magnet region mesh and segments max element size parameter
            if isinstance(lam, LamSlotM):
                Hmag = (
                    lam.slot.comp_height_active()
                )  # For LamSlotMagNS => slot is North slot
                FEMM_dict["mesh"][label]["meshsize_magnet"] = Hmag / 4 / Kmesh_fineness
                FEMM_dict["mesh"][label]["elementsize_magnet"] = Hmag / 4 / Kmesh_fineness
            elif isinstance(lam, LamH):
                Hmag = lam.get_hole_list()[0].comp_height()
                FEMM_dict["mesh"][label]["meshsize_magnet"] = Hmag / 4 / Kmesh_fineness
                FEMM_dict["mesh"][label]["elementsize_magnet"] = Hmag / 4 / Kmesh_fineness
            else:
                FEMM_dict["mesh"][label]["meshsize_magnet"] = None

        # airgap region mesh and segments max element size parameter
        Wgap_mec = machine.comp_width_airgap_mec()
        if isinstance(machine, MachineSIPMSM):
            FEMM_dict["mesh"]["meshsize_airgap"] = Wgap_mec / 10 / Kmesh_fineness
            FEMM_dict["mesh"]["elementsize_airgap"] = Wgap_mec / 10 / Kmesh_fineness
        else:
            FEMM_dict["mesh"]["meshsize_airgap"] = Wgap_mec / 3 / Kmesh_fineness
            FEMM_dict["mesh"]["elementsize_airgap"] = Wgap_mec / 3 / Kmesh_fineness

        # mesh parameter for basic air regions (ventilation ducts etc)
        Hry = machine.get_lam_by_label(ROTOR_LAB).comp_height_yoke()
        FEMM_dict["mesh"]["meshsize_air"] = Hry / 4 / Kmesh_fineness

        # Set groups (to select area by type)
        FEMM_dict["groups"] = dict()
        for grp in FEMM_GROUPS:
            if grp != "lam_group_list":
                FEMM_dict["groups"][grp] = FEMM_GROUPS[grp]["ID"]
        grp_max = max(FEMM_dict["groups"].values())

        # Adding lam_group_list linking lam name to related ID
        FEMM_dict["groups"]["lam_group_list"] = dict()
        for key, val in FEMM_GROUPS["lam_group_list"].items():
            FEMM_dict["groups"]["lam_group_list"][key] = list(val)

        # Adding a group for each magnet on the lamination
        if isinstance(machine.rotor, (LamSlotM, LamH)):
            nb_mag = machine.rotor.get_magnet_number(sym=sym)
            ndigit = max(len(str(nb_mag)), len(str(grp_max)) - 1)
            grp0 = FEMM_dict["groups"]["GROUP_RM"] * 10**ndigit
            list_mag = [grp0 + ii for ii in range(nb_mag)]
            FEMM_dict["groups"]["GROUP_RM"] = list_mag
            FEMM_dict["groups"]["lam_group_list"][machine.rotor.get_label()].extend(
                list_mag
            )

        # Init empty list
        FEMM_dict["materials"] = list()
        FEMM_dict["circuits"] = list()

        return FEMM_dict
    from numpy import zeros


    def comp_FEMM_Phi_wind(femm, qs, Npcp, is_stator, L1, L2, sym, is_rescale_flux=True):
        """Compute the total flux linkage of the winding phases

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        qs : int
            number of phases
        Npcp : int
            number of parallel circuits per phase (maximum 2p)
        is_stator : bool
            true if windings are stator windings
        L1 : float
            stator length for rescaling flux linkage
        L2 : float
            rotor length for rescaling flux linkage
        sym : int
            symmetry factor (ie. 1 = full machine, 2 = half machine ...)
        is_rescale_flux : bool
            True if rescaling should be applied

        Returns
        -------
        Phi_wind : float
            fluxlinkage of the winding phases [Vs]

        """
        Phi_wind = zeros((1, qs))

        if is_stator:
            label = "Circs"
        else:
            label = "Circr"

        # For each phase/circuit
        for q in range(qs):
            try:
                PropCirc = femm.mo_getcircuitproperties(label + str(q))
                # rescaling to account for end winding flux
                if is_rescale_flux:
                    Kphi = L1 / L2
                else:
                    Kphi = 1
                # flux linkage of phase q in Wb=Vs=HA
                Phi_wind[0, q] = sym * PropCirc[2] * Kphi / Npcp
            except Exception:
                Phi_wind[0, q] = None
        return Phi_wind
    def comp_FEMM_torque(femm, rotor_groups, sym=1):
        """Compute the torque of the current FEMM simulation result
        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        FEMM_dict : dict
            dict containig FEMM parameters
        """

        # Select rotor groups
        femm.mo_seteditmode("area")
        for grp in rotor_groups:
            femm.mo_groupselectblock(grp)
        Tem = sym * femm.mo_blockintegral(22)

        femm.mo_clearblock()

        return Tem
