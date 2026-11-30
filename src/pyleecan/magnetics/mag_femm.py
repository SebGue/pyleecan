    # -*- coding: utf-8 -*-

    import os
    from os.path import join, isdir


    def get_path_save(self, output):
        """Return the path to save the FEMM simulation

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the FEMM simulation

        """
        path_res = output.get_path_result()

        save_dir = join(path_res, "Femm")
        if not os.path.exists(save_dir):
            os.makedirs(save_dir)

        return save_dir
    # -*- coding: utf-8 -*-

    from os.path import join


    def get_path_save_fem(self, output):
        """Return the path to save the FEMM simulation

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the .fem file

        """
        save_dir = self.get_path_save(output)

        if self.file_name not in [None, ""]:
            if self.file_name[-4:] != ".fem":
                file_name = self.file_name + ".fem"
            else:
                file_name = self.file_name
        elif output.simu.machine.name not in [None, ""]:
            file_name = output.simu.machine.name + "_model.fem"
        elif output.simu.name not in [None, ""]:
            file_name = output.simu.name + "_model.fem"
        else:  # Default name
            file_name = "FEMM_simulation.fem"

        return join(save_dir, file_name)
    from os import remove, rename
    from os.path import isfile, splitext

    from numpy import all, cos, pi, roll, sin, zeros

    from ....Classes._FEMMHandler import _FEMMHandler
    from ....Functions.FEMM.comp_FEMM_Phi_wind import comp_FEMM_Phi_wind
    from ....Functions.FEMM.comp_FEMM_torque import comp_FEMM_torque
    from ....Functions.FEMM.update_FEMM_simulation import update_FEMM_simulation


    def solve_FEMM(
        self,
        femm,
        output,
        out_dict,
        FEMM_dict,
        sym,
        Nt,
        angle,
        Is,
        Ir,
        angle_rotor,
        is_close_femm,
        filename=None,
        start_t=0,
        end_t=None,
        Nmess=4,
    ):
        """
        Solve FEMM model to calculate airgap flux density, torque instantaneous/average/ripple values,
        flux induced in stator windings and flux density, field and permeability maps

        Parameters
        ----------
        self: MagFEMM
            A MagFEMM object
        femm: _FEMMHandler
            Object to handle FEMM
        output: Output
            An Output object
        out_dict: dict
            Dict containing the following quantities to update for each time step:
                Br : ndarray
                    Airgap radial flux density (Nt,Na) [T]
                Bt : ndarray
                    Airgap tangential flux density (Nt,Na) [T]
                Tem : ndarray
                    Electromagnetic torque over time (Nt,) [Nm]
                Phi_wind : list of ndarray # TODO should it rather be a dict with lam label?
                    List of winding flux with respect to Machine.get_lamlist (qs,Nt) [Wb]
        FEMM_dict : dict
            Dict containing FEMM model parameters
        sym: int
            Spatial symmetry factor
        Nt: int
            Number of time steps for calculation
        angle: ndarray
            Angle vector for calculation
        Is : ndarray
            Stator current matrix (qs,Nt) [A]
        Ir : ndarray
            Stator current matrix (qs,Nt) [A]
        angle_rotor: ndarray
            Rotor angular position vector (Nt,)
        is_close_femm: bool
            True to close FEMM handler in the end
        filename: str
            Path to FEMM model to open
        start_t: int
            Index of first time step (0 by default, used for parallelization)
        end_t: int
            Index of last time step (Nt by default, used for parallelization)

        Returns
        -------
        B_elem: ndarray
            3D Magnetic flux density for each element (Nelem, 3) [T]
        H_elem : ndarray
            3D Magnetic field for each element (Nelem, 3) [A/m]
        mu_elem : ndarray
            Magnetic relative permeability for each element (Nelem,1) []
        A_node : ndarray
            Magnetic Vector Potential for each node (Nnode,1) []
        meshFEMM: MeshMat
            Object containing magnetic mesh
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        A_elem : ndarray
            Magnetic Vector Potential for each elem (Nelem,1) []

        """

        logger = self.get_logger()
        is_sliding_band = self.is_sliding_band

        if filename is not None:
            # Open FEMM instance if filename is not None (parallel case)
            try:
                # Try to open FEMM instance if handler already exists (first parallelized handler)
                femm.openfemm(1)
            except Exception:
                # Create a new FEMM handler in case of parallelization on another FEMM instance
                femm = _FEMMHandler()
                output.mag.internal.handler_list.append(femm)
                # Open a new FEMM instance associated to new handler
                femm.openfemm(1)
            # Open FEMM file
            femm.opendocument(filename)
        else:
            # FEMM instance and file is already open, get filename from output
            filename = self.get_path_save_fem(output)

        if is_sliding_band and self.is_set_previous:
            # Check result .ans file existence and delete it if it exists
            ans_file = (
                (splitext(filename)[0] + ".ans").replace("\\", "/").replace("//", "/")
            )
            if isfile(ans_file):
                logger.debug("Delete existing result .ans file at: " + ans_file)
                remove(ans_file)

        if not is_sliding_band:
            fileinit_fem = self.get_path_save_fem(output)
            fileinit_ans = fileinit_fem[:-4] + ".ans"
            filetemp_fem = fileinit_fem[:-4] + "_temp.fem"
            filetemp_ans = fileinit_fem[:-4] + "_temp.ans"

        # Take last time step at Nt by default
        if end_t is None:
            end_t = Nt

        # Number of angular steps
        Na = angle.size

        # Loading parameters for readibility
        machine = output.simu.machine

        if self.Rag_enforced is not None:
            # Take enforced value
            Rag = self.Rag_enforced
        else:
            Rag = machine.comp_Rgap_mec()

        save_path = self.get_path_save(output)
        is_internal_rotor = machine.rotor.is_internal
        if "Phi_wind" in out_dict:
            qs = {}
            Npcp = {}
            for key in out_dict["Phi_wind"].keys():
                lam = machine.get_lam_by_label(key)
                qs[key] = out_dict["Phi_wind"][key].shape[1]  # Winding phase number
                Npcp[key] = lam.winding.Npcp  # parallel paths

        # Account for initial angular shift of stator and rotor and apply it to the sliding band
        angle_shift = self.angle_rotor_shift - self.angle_stator_shift

        B_elem = None
        H_elem = None
        mu_elem = None
        meshFEMM = None
        groups = None
        A_node = None
        A_elem = None

        # Check current values
        if all(Is == 0):
            Is = None
        if all(Ir == 0):
            Ir = None

        k1 = 0
        k2 = 0
        Nloop = end_t - start_t
        # Compute the data for each time step
        for ii in range(start_t, end_t):
            if Nloop > Nmess:
                if k1 >= round(k2 * Nloop / Nmess):
                    logger.info("Solving time steps: " + str(int(k2 / Nmess * 100)) + "%")
                    k2 += 1

            elif ii == 0:
                logger.info("Computing Airgap Flux in FEMM")
            k1 += 1

            if not is_sliding_band:
                # Reload model for each time step if no sliding band
                if ii > start_t:
                    femm.opendocument(fileinit_fem)
                femm.mi_saveas(filetemp_fem)

            # Update rotor position and currents
            update_FEMM_simulation(
                femm=femm,
                FEMM_dict=FEMM_dict,
                is_sliding_band=is_sliding_band,
                is_internal_rotor=is_internal_rotor,
                angle_rotor=angle_rotor + angle_shift,
                Is=Is,
                Ir=Ir,
                ii=ii,
            )

            # Check if there is a previous solution file to speed up non-linear iterations
            if is_sliding_band and self.is_set_previous and ii > start_t:
                if isfile(ans_file):
                    # Setup .ans file path in FEMM model
                    femm.mi_setprevious(ans_file, 0)
                else:
                    logger.warning("Cannot reuse result .ans file: " + ans_file)
            else:
                # Make sure that no file path is filled in FEMM model
                femm.mi_setprevious("", 0)

            # Run the computation
            femm.mi_analyze()

            # Load results
            femm.mi_loadsolution()

            # Get the flux result
            if is_sliding_band:
                for jj in range(Na):
                    (
                        out_dict["B_{rad}"][ii, jj],
                        out_dict["B_{circ}"][ii, jj],
                    ) = femm.mo_getgapb("bc_ag2", angle[jj] * 180 / pi)
            else:
                for jj in range(Na):
                    B = femm.mo_getb(Rag * cos(angle[jj]), Rag * sin(angle[jj]))
                    out_dict["B_{rad}"][ii, jj] = B[0] * cos(angle[jj]) + B[1] * sin(
                        angle[jj]
                    )
                    out_dict["B_{circ}"][ii, jj] = -B[0] * sin(angle[jj]) + B[1] * cos(
                        angle[jj]
                    )

            # Compute the torque
            if self.is_calc_torque_energy:
                label_rot = machine.rotor.get_label()
                rotor_groups = FEMM_dict["groups"]["lam_group_list"][label_rot]
                out_dict["Tem"][ii] = comp_FEMM_torque(
                    femm, rotor_groups=rotor_groups, sym=sym
                )

            if "Phi_wind" in out_dict:
                # Phi_wind computation
                # TODO fix inconsistency for multi lam machines here
                for key in out_dict["Phi_wind"].keys():
                    out_dict["Phi_wind"][key][ii, :] = comp_FEMM_Phi_wind(
                        femm,
                        qs[key],
                        Npcp[key],
                        is_stator=machine.get_lam_by_label(key).is_stator,
                        L1=machine.stator.L1,
                        L2=machine.rotor.L1,
                        sym=sym,
                    )

            # Load mesh data & solution
            if self.is_get_meshsolution:
                # Get mesh data and magnetic quantities from .ans file
                meshFEMMi, Bi, Hi, mui, Ani, groupsi, Aei = self.get_FEMM_mesh_results(
                    femm,
                    FEMM_dict,
                    save_path,
                    j_t0=ii,
                    id_worker=start_t,
                    is_get_mesh=ii == start_t,
                )

                # Store magnetic flux density, field and relative permeability for the current time step

                # Initialize mesh and magnetic quantities for first time step
                if ii == start_t:
                    meshFEMM = meshFEMMi
                    groups = groupsi
                    Nelem = meshFEMM.element_dict["triangle"].nb_element
                    Nnode = meshFEMM.node.nb_node
                    Nt0 = end_t - start_t
                    B_elem = zeros([Nt0, Nelem, 3])
                    H_elem = zeros([Nt0, Nelem, 3])
                    mu_elem = zeros([Nt0, Nelem])
                    A_node = zeros([Nt0, Nnode])
                    A_elem = zeros([Nt0, Nelem])

                # Shift time index ii in case start_t is not 0 (parallelization)
                ii0 = ii - start_t

                B_elem[ii0, :, 0:2] = Bi
                H_elem[ii0, :, 0:2] = Hi
                mu_elem[ii0, :] = mui
                A_node[ii0, :] = Ani
                A_elem[ii0, :] = Aei

            if not is_sliding_band:
                femm.mi_close()
                femm.mo_close

        if Nloop > Nmess and Nt > 1 and k2 <= Nmess:
            logger.info("Solving time step: 100%")

        # Shift to take into account stator position
        if self.angle_stator_shift != 0:
            roll_id = int(self.angle_stator_shift * Na / (2 * pi))
            out_dict["B_{rad}"] = roll(out_dict["B_{rad}"], roll_id, axis=1)
            out_dict["B_{circ}"] = roll(out_dict["B_{circ}"], roll_id, axis=1)

        if not is_sliding_band:
            # Remove initial .fem
            if isfile(fileinit_fem):
                remove(fileinit_fem)
            # Remove initial .fem
            if isfile(fileinit_ans):
                remove(fileinit_ans)
            # Rename .fem and .ans files to initial names
            rename(filetemp_fem, fileinit_fem)
            rename(filetemp_ans, fileinit_ans)

        # Close FEMM handler
        if is_close_femm:
            femm.closefemm()
            output.mag.internal.handler_list.remove(femm)

        out_dict["Rag"] = Rag

        return B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem
    from multiprocessing import cpu_count
    from multiprocessing.dummy import Pool
    from os import remove
    from shutil import copyfile

    from numpy import concatenate

    from ....Classes._FEMMHandler import _FEMMHandler


    def solve_FEMM_parallel(
        self,
        femm,
        output,
        out_dict,
        FEMM_dict,
        sym,
        Nt,
        angle,
        Is,
        Ir,
        angle_rotor,
        filename,
    ):
        """
        Same as solve_FEMM including parallelization on several workers

        Parameters
        ----------
        self: MagFEMM
            A MagFEMM object
        femm: FEMMHandler
            Object to handle FEMM
        output: Output
            An Output object
        out_dict: dict
            Dict containing the following quantities to update for each time step:
                Br : ndarray
                    Airgap radial flux density (Nt,Na) [T]
                Bt : ndarray
                    Airgap tangential flux density (Nt,Na) [T]
                Tem : ndarray
                    Electromagnetic torque over time (Nt,) [Nm]
                Phi_wind_stator : ndarray
                    Stator winding flux (qs,Nt) [Wb]
        FEMM_dict : dict
            Dict containing FEMM model parameters
        sym: int
            Spatial symmetry factor
        Nt: int
            Number of time steps for calculation
        angle: ndarray
            Angle vector for calculation
        Is : ndarray
            Stator current matrix (qs,Nt) [A]
        Ir : ndarray
            Stator current matrix (qs,Nt) [A]
        angle_rotor: ndarray
            Rotor angular position vector (Nt,)
        filename: str
            Path to FEMM model to open

        Returns
        -------
        B: ndarray
            3D Magnetic flux density for all time steps and each element (Nt, Nelem, 3) [T]
        H : ndarray
            3D Magnetic field for all time steps and each element (Nt, Nelem, 3) [A/m]
        mu : ndarray
            Magnetic relative permeability for all time steps and each element (Nt, Nelem) []
        mesh: MeshMat
            Object containing magnetic mesh at first time step
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        """

        # The following function must be in solve_FEMM_parallel to access
        # to its variable without passing them in arguments
        def solve_FEMM_single(femm_handler, filename, start_t, end_t):
            """
            Call FEMM to compute airgap flux density from start_t to end_t timesteps

            This function is called in threads, the shared memory enable to modify global variable
            defined in solve_FEMM_parallel such as Br and Bt

            Parameters
            ----------

            femm_handler : _FEMMHandler
                FEMM handler
            filename : str
                .fem file path
            start_t : int
                first timestep to compute
            end_t: int
                last timestep to compute

            Returns
            -------
            B: ndarray
                3D Magnetic flux density for time steps of the current FEMM instance and each element (Nt0, Nelem, 3) [T]
            H : ndarray
                3D Magnetic field for time steps of the current FEMM instance and each element (Nt0, Nelem, 3) [A/m]
            mu : ndarray
                Magnetic relative permeability for time steps of the current FEMM instance and each element (Nt0, Nelem) []
            mesh: MeshMat
                Object containing magnetic mesh at first time step of the current FEMM instance
            groups: dict
                Dict whose values are group label and values are array of indices of related elements

            """

            B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem = self.solve_FEMM(
                femm_handler,
                output,
                out_dict,
                FEMM_dict,
                sym=sym,
                Nt=Nt,
                angle=angle,
                Is=Is,
                Ir=Ir,
                angle_rotor=angle_rotor,
                is_close_femm=True,
                filename=filename,
                start_t=start_t,
                end_t=end_t,
            )

            return B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem

        # Init mesh solution as None since array allocation can only be done once
        # number of elements is known, i.e. after first time step resolution
        B_elem, H_elem, mu_elem, meshFEMM, groups, A_node, A_elem = (
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        )

        # Loading parameters for readibility
        if filename is not None:
            fem_file = filename
        else:
            fem_file = self.get_path_save_fem(output)
        nb_worker = self.nb_worker
        logger = self.get_logger()

        # Check method parameters
        if nb_worker > cpu_count():
            logger.warning(
                f"Parallelization is set on {nb_worker} threads while "
                + f"your computer only has {cpu_count()}."
            )
        if nb_worker > Nt:
            logger.debug(
                f"{nb_worker} workers requested for {Nt} time steps. "
                + f"Using {Nt} workers instead"
            )
            nb_worker = Nt

        # Copy femm file and create lists to split the tasks
        nb_task_worker = []  # nb of task for each worker
        nb_task_to_split = Nt  # number of task remaining to split
        for w in range(nb_worker, 0, -1):
            # Copy the file
            copyfile(fem_file, fem_file[:-4] + "_" + str(w) + ".fem")
            # Compute the number of task for this worker
            nb_task_worker.append(nb_task_to_split // w + ((nb_task_to_split % w) > 0))
            # Remove the number of task of this worker from the number of remaining tasks
            nb_task_to_split -= nb_task_worker[-1]

        # Define the argument lists:
        #   - femm_handler
        #   - femm_file
        #   - start_time : index of the first time step to compute
        #   - end_time : index of the last time step to compute
        femm_handler = [_FEMMHandler() for i in range(nb_worker)]
        femm_files = [
            fem_file[:-4] + "_" + str(i) + ".fem" for i in range(1, nb_worker + 1)
        ]
        start_time_list = [sum(nb_task_worker[:i]) for i in range(nb_worker)]
        end_time_list = [sum(nb_task_worker[: i + 1]) for i in range(nb_worker)]

        # Gathering the different arguments for each instance
        args = [
            [i, j, k, l]
            for i, j, k, l in zip(femm_handler, femm_files, start_time_list, end_time_list)
        ]

        # append femm_handler to handler_list
        output.mag.internal.handler_list.extend(femm_handler)
        # Creating threads pool
        with Pool(nb_worker) as p:
            results = p.starmap(solve_FEMM_single, args)

        # Building mesh solution
        if self.is_get_meshsolution:
            B_elem = concatenate([res[0] for res in results], axis=0)
            H_elem = concatenate([res[1] for res in results], axis=0)
            mu_elem = concatenate([res[2] for res in results], axis=0)
            A_node = concatenate([res[3] for res in results], axis=0)
            meshFEMM = results[0][4]
            groups = results[0][5]
            A_elem = concatenate([res[6] for res in results], axis=0)

        # Remove temporary .fem and .ans files
        for w in range(nb_worker, 0, -1):
            try:
                remove(fem_file[:-4] + "_" + str(w) + ".fem")
            except Exception:
                filename = fem_file[:-4] + "_" + str(w) + ".fem"
                self.get_logger().warning("Could not remove file: " + filename)

            try:
                remove(fem_file[:-4] + "_" + str(w) + ".ans")
            except Exception:
                filename = fem_file[:-4] + "_" + str(w) + ".ans"
                self.get_logger().warning("Could not remove file: " + filename)

        return B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem
