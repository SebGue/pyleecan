    from numpy import zeros

    from ....Classes._FEMMHandler import _FEMMHandler
    from ....Classes.OutMagFEMM import OutMagFEMM
    from ....Functions.FEMM.draw_FEMM import draw_FEMM
    from ....Functions.labels import STATOR_LAB


    def comp_flux_airgap(self, output, axes_dict, Is_val=None, Ir_val=None):
        """Build and solve FEMM model to calculate and store magnetic quantities

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object
        axes_dict: {Data}
            Dict of axes used for magnetic calculation

        Returns
        -------
        out_dict: dict
            Dict containing the following quantities:
                Br : ndarray
                    Airgap radial flux density (Nt,Na) [T]
                Bt : ndarray
                    Airgap tangential flux density (Nt,Na) [T]
                Tem : ndarray
                    Electromagnetic torque over time (Nt,) [Nm]
                Phi_wind_stator : ndarray
                    Stator winding flux (qs,Nt) [Wb]
                Phi_wind : dict
                    Dict of winding fluxlinkage with respect to Machine.get_lam_list_label (qs,Nt) [Wb]
                meshsolution: MeshSolution
                    MeshSolution object containing magnetic quantities B, H, mu for each time step
        """

        logger = self.get_logger()

        # Init output
        out_dict = dict()
        if output.mag.internal is None:
            output.mag.internal = OutMagFEMM()

        # Get time and angular axes
        Angle = axes_dict["angle"]
        Time = axes_dict["time"]

        # Set the angular symmetry factor according to the machine and check if it is anti-periodic
        sym, is_antiper_a = Angle.get_periodicity()

        # Import angular vector from Data object
        angle = Angle.get_values(
            is_oneperiod=self.is_periodicity_a,
            is_antiperiod=is_antiper_a and self.is_periodicity_a,
        )
        Na = angle.size

        # Check if the time axis is anti-periodic
        _, is_antiper_t = Time.get_periodicity()

        # Number of time steps
        time = Time.get_values(
            is_oneperiod=self.is_periodicity_t,
            is_antiperiod=is_antiper_t and self.is_periodicity_t,
        )
        Nt = time.size

        # Get rotor angular position
        angle_rotor = output.get_angle_rotor()[0:Nt]

        # Setup the FEMM simulation
        # Geometry building and assigning property in FEMM
        # Instanciate a new FEMM
        femm = _FEMMHandler()
        output.mag.internal.handler_list.append(femm)
        if self.import_file is None:
            path_femm = self.get_path_save_fem(output)
            logger.debug("Drawing machine in FEMM at " + path_femm)
            FEMM_dict = draw_FEMM(
                femm,
                output,
                is_mmfr=self.is_mmfr,
                is_mmfs=self.is_mmfs,
                sym=sym,
                is_antiper=is_antiper_a,
                type_calc_leakage=self.type_calc_leakage,
                is_remove_ventS=self.is_remove_ventS,
                is_remove_ventR=self.is_remove_ventR,
                is_remove_slotS=self.is_remove_slotS,
                is_remove_slotR=self.is_remove_slotR,
                type_BH_stator=self.type_BH_stator,
                type_BH_rotor=self.type_BH_rotor,
                kgeo_fineness=self.Kgeo_fineness,
                kmesh_fineness=self.Kmesh_fineness,
                user_FEMM_dict=self.FEMM_dict_enforced,
                path_save=path_femm,
                is_sliding_band=self.is_sliding_band,
                transform_list=self.transform_list,
                rotor_dxf=self.rotor_dxf,
                stator_dxf=self.stator_dxf,
                is_fast_draw=self.is_fast_draw,
                T_mag=self.T_mag,
            )
        else:
            logger.debug("Reusing the FEMM file: " + self.import_file)
            if output.mag.internal.FEMM_dict is not None:
                FEMM_dict = output.mag.internal.FEMM_dict
            else:
                FEMM_dict = self.FEMM_dict_enforced

        # Init flux arrays in out_dict
        out_dict["B_{rad}"] = zeros((Nt, Na))
        out_dict["B_{circ}"] = zeros((Nt, Na))
        if self.is_calc_torque_energy:
            # Init torque array in out_dict
            out_dict["Tem"] = zeros(Nt)
        # Init lamination winding flux list of arrays in out_dict
        machine = output.simu.machine
        out_dict["Phi_wind"] = {}
        axes_dict_elec = output.elec.axes_dict
        for label in machine.get_lam_list_label():
            if "phase_" + label in axes_dict_elec:
                qs = axes_dict_elec["phase_" + label].get_length(is_smallestperiod=True)
                out_dict["Phi_wind"][label] = zeros((Nt, qs))
        # delete 'Phi_wind' if empty
        if len(out_dict["Phi_wind"]) == 0:
            out_dict.pop("Phi_wind")

        # Solve for all time step and store all the results in out_dict
        if self.nb_worker > 1:
            # A Femm handler will be created for each worker
            femm.closefemm()
            output.mag.internal.handler_list.remove(femm)
            # With parallelization
            (
                B_elem,
                H_elem,
                mu_elem,
                A_node,
                meshFEMM,
                groups,
                A_elem,
            ) = self.solve_FEMM_parallel(
                femm,
                output,
                out_dict,
                FEMM_dict=FEMM_dict,
                sym=sym,
                Nt=Nt,
                angle=angle,
                Is=Is_val,
                Ir=Ir_val,
                angle_rotor=angle_rotor,
                filename=self.import_file,
            )
        else:
            # Without parallelization
            B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem = self.solve_FEMM(
                femm,
                output,
                out_dict,
                FEMM_dict=FEMM_dict,
                sym=sym,
                Nt=Nt,
                angle=angle,
                Is=Is_val,
                Ir=Ir_val,
                angle_rotor=angle_rotor,
                is_close_femm=self.is_close_femm,
                filename=self.import_file,
            )

        # Store FEMM_dict in to avoid drawing the machine several times
        output.mag.internal.FEMM_dict = FEMM_dict

        # Store stator winding flux
        if STATOR_LAB + "-0" in out_dict["Phi_wind"].keys():
            out_dict["Phi_wind_stator"] = out_dict["Phi_wind"][STATOR_LAB + "-0"]

        # Store mesh data & solution
        if self.is_get_meshsolution and B_elem is not None:
            if self.is_periodicity_t:
                # Reduce output quantities to original number of time steps
                Nt_S = axes_dict["time_S"].get_length(is_smallestperiod=True)
                quantity_list = [
                    "B_{rad}",
                    "B_{circ}",
                    "Phi_wind",
                    "Tem",
                    "Phi_wind_stator",
                ]
                for quantity in quantity_list:
                    if quantity in out_dict:
                        if quantity == "Phi_wind":
                            for key, val in out_dict[quantity].items():
                                out_dict[quantity][key] = val[:Nt_S, ...]
                        else:
                            out_dict[quantity] = out_dict[quantity][:Nt_S, ...]

            # self.build_meshsolution_dict(
            #     out_dict,
            #     axes_dict,
            #     B_elem,
            #     H_elem,
            #     mu_elem,
            #     A_node,
            #     meshFEMM,
            #     groups,
            #     A_elem,
            # )

            self.build_meshsolution(
                out_dict,
                axes_dict,
                B_elem,
                H_elem,
                mu_elem,
                A_node,
                meshFEMM,
                groups,
                A_elem,
            )

        return out_dict
    import os
    from os.path import join

    import numpy as np

    from ....Classes.ElementMat import ElementMat
    from ....Classes.FPGNTri import FPGNTri
    from ....Classes.MeshMat import MeshMat
    from ....Classes.NodeMat import NodeMat
    from ....Classes.RefTriangle3 import RefTriangle3
    from ....Classes.ScalarProductL2 import ScalarProductL2
    from ....definitions import MAIN_DIR
    from ....Functions.FEMM import FEMM_GROUPS


    def get_FEMM_mesh_results(
        self, femm, FEMM_dict, save_path, j_t0, id_worker=0, is_get_mesh=False
    ):
        """Load the mesh data and solution data. FEMM must be working and a simulation must have been solved.

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        femm : FEMMHandler
            client to send command to a FEMM instance
        save_path: str
            Full path to folder in which to save results
        j_t0 : int
            time step index
        id_worker : int
            worker index
        is_get_mesh : bool
            True to load and create the mesh or not

        Returns
        -------
        mesh: MeshMat
            Object containing magnetic mesh
        B : ndarray
                3D Magnetic flux density for each element (Nelem, 3) [T]
        H : ndarray
            3D Magnetic field for each element (Nelem, 3) [A/m]
        mu : ndarray
            Magnetic relative permeability for each element (Nelem,1) []
        A : ndarray
            Magnetic Vector Potential for each node (Nnode,1) []
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        A_elem : ndarray
            Magnetic Vector Potential for each elem (Nelem,1) []

        """

        idworker = str(id_worker)  # For parallelization TODO

        path_txt = join(MAIN_DIR, "Functions", "FEMM")
        path_lua_in = join(path_txt, "get_mesh_data_FEMM.lua")
        path_lua_out = join(save_path, "get_mesh_data_FEMM" + idworker + ".lua")
        path_txt_out = save_path + "\\"
        path_txt_out = path_txt_out.replace("\\", "/")

        # Create a new LUA script with current paths
        file_lua = open(path_lua_in, "r")
        text_lua = file_lua.read()
        file_lua.close()
        text_lua = text_lua.replace("my_path_txt", path_txt_out)
        text_lua = text_lua.replace("my_id_worker", idworker)

        file_lua_out = open(path_lua_out, "w")
        file_lua_out.write(text_lua)
        file_lua_out.close()

        # Run the LUA externally using FEMM LUA console and store the data in the
        # temporary text files
        path_lua_out2 = path_lua_out.replace("\\", "/")
        femm.callfemm('dofile("' + path_lua_out2 + '")')

        # Delete the LUA script
        os.remove(path_lua_out)

        # Save MeshMat for only 1 time step with sliding band
        path_node = join(save_path, "nodes" + idworker + ".txt")
        path_element = join(save_path, "elements" + idworker + ".txt")
        results_nodes = np.loadtxt(path_node, delimiter=" ")
        if is_get_mesh:
            # Read the nodes and elements files
            listElem0 = np.loadtxt(path_element, dtype="f", delimiter=" ").astype(
                np.float64
            )
            NbNd = len(results_nodes)
            NbElem = len(listElem0)

            # Node list
            listNd = np.zeros(shape=(NbNd, 3))
            listNd[:, 0] = results_nodes[:, 0]
            listNd[:, 1] = results_nodes[:, 1]

            # Element list
            # listElem = np.zeros(shape=(NbElem, 3))
            listElem = listElem0[:, 0:3] - 1

            mesh = MeshMat()
            mesh.element_dict["triangle"] = ElementMat(
                connectivity=listElem,
                nb_element=NbElem,
                nb_node_per_element=3,
                indice=np.linspace(0, NbElem - 1, NbElem, dtype=int),
            )
            mesh.element_dict["triangle"].ref_element = RefTriangle3(epsilon=1e-9)
            mesh.element_dict["triangle"].gauss_point = FPGNTri(nb_gauss_point=1)
            mesh.element_dict["triangle"].scalar_product = ScalarProductL2()

            mesh.node = NodeMat(
                coordinate=listNd[:, 0:2],
                nb_node=NbNd,
                indice=np.linspace(0, NbNd - 1, NbNd, dtype=int),
            )
            # get all groups that are in the FEMM model
            groups = dict()
            for grp, val in FEMM_dict["groups"].items():
                if grp != "lam_group_list":
                    idx = FEMM_GROUPS[grp]["ID"]
                    name = FEMM_GROUPS[grp]["name"]
                    if isinstance(val, list):
                        # Create a sub group for each index of the list, e.g for magnets
                        ind = np.array([], dtype=int)
                        for ii, id_i in enumerate(val):
                            name_i = name + "_" + str(ii)
                            ind_i = np.where(listElem0[:, 6] == id_i)[0]
                            if ind_i.size > 0:
                                # Store the list of indices for the ith subgroup
                                groups[name_i] = (
                                    mesh.element_dict["triangle"].indice[ind_i].tolist()
                                )
                                # Concatenate all sub groups to keep the main group of rotor magnets
                                ind = np.concatenate((ind, ind_i))
                    else:
                        # Create a group with all elements og group indice idx
                        ind = np.where(listElem0[:, 6] == idx)[0]

                    if ind.size > 0:
                        groups[name] = mesh.element_dict["triangle"].indice[ind].tolist()
        else:
            mesh = None
            groups = None

        # Delete text files
        os.remove(path_node)
        os.remove(path_element)

        # Read the results file
        path_results = join(save_path, "results" + idworker + ".txt")
        results = np.loadtxt(path_results, delimiter=" ")

        # Delete text files
        os.remove(path_results)

        B = results[:, 0:2]
        H = results[:, 2:4]
        mu = results[:, 4]
        A_elem = results[:, 5]
        A = results_nodes[:, 2]

        return mesh, B, H, mu, A, groups, A_elem
