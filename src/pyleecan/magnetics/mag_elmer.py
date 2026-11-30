    # -*- coding: utf-8 -*-
    from os.path import join
    import subprocess

    from ....Functions.GMSH.draw_GMSH import draw_GMSH
    from ....Classes.OutMagElmer import OutMagElmer
    from ....Methods.Simulation.MagElmer import _get_BP_dict


    def comp_flux_airgap(self, output, axes_dict, Is_val=None, Ir_val=None):
        """Build and solve Elmer model to calculate and store magnetic quantities

        Parameters
        ----------
        self : MagElmer
            a MagElmer object
        output : Output
            an Output object
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        """

        # Init output dict
        out_dict = dict()
        if output.mag.internal is None:
            output.mag.internal = OutMagElmer()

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
        # Na = angle.size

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

        # Setup the Elmer simulation
        # Geometry building
        gmsh_filename = self.get_path_save_fea(output) + ".msh"
        if not self.import_file:  # True if None or len == 0
            self.get_logger().debug("Drawing machine in GMSH...")
            output.mag.internal.FEA_dict = draw_GMSH(
                output=output,
                sym=sym,
                boundary_prop=_get_BP_dict(),
                is_lam_only_S=False,
                is_lam_only_R=False,
                user_mesh_dict=self.FEA_dict,
                is_sliding_band=True,
                is_airbox=True,
                path_save=gmsh_filename,
            )

        else:
            self.get_logger().debug("Reusing the FEA file: " + self.import_file)
            # output.mag.internal.FEA_dict = self.FEA_dict
            pass

        # post process GMSH mesh with ElmerGrid
        if not self.gen_elmer_mesh(output):
            print("Something went wrong!")

        # elmermesh_folder = self.get_path_save_fea(output)
        # cmd_elmergrid = [
        #     "ElmerGrid",
        #     "14",
        #     "2",
        #     gmsh_filename,
        #     "-2d",
        #     "-autoclean",
        #     "-names",
        #     "-out",
        #     elmermesh_folder,
        # ]
        # process_elmergrid = subprocess.Popen(
        #     cmd_elmergrid, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        # )
        # (stdout, stderr) = process_elmergrid.communicate()
        #
        # process_elmergrid.wait()
        # if process_elmergrid.returncode != 0:
        #     print(stdout)
        #     print(stderr)
        #     # pass

        # setup Elmer solver
        # TODO add respective functions or methods

        # Solve for all time step and store all the results in output
        Br, Bt, Bz, Tem, Phi_wind_stator = self.solve_FEA(
            output, sym, angle, time, angle_rotor, Is_val, Ir_val
        )

        # Store standards Magnetics outputs in out_dict
        out_dict["B_{rad}"] = Br
        out_dict["B_{circ}"] = Bt
        out_dict["B_{ax}"] = Bz
        out_dict["Tem"] = Tem
        out_dict["Phi_wind_stator"] = Phi_wind_stator

        # TODO store other Elmer outputs in out_dict

        return out_dict
    # -*- coding: utf-8 -*-
    import subprocess

    from ....Functions.get_path_binary import get_path_binary


    def gen_elmer_mesh(self, output):
        """Call ElmerGrid process to convert mesh from Gmsh format to Elmer's compatible

        Parameters
        ----------
        self : Magnetic
            a Magnetic object
        output : Output
            an Output object (to update)

        Returns
        -------
        success: {Boolean}
            Status flag
        """
        # ElmerGrid v8.4 must be installed and in the PATH
        project_name = self.get_path_save_fea(output)
        gmsh_filename = project_name + ".msh"
        elmermesh_folder = project_name
        ElmerGrid_binary = get_path_binary("ElmerGrid")
        cmd_elmergrid = [
            ElmerGrid_binary,
            "14",
            "2",
            gmsh_filename,
            "-2d",
            "-autoclean",
            "-names",
            "-out",
            elmermesh_folder,
        ]
        self.get_logger().info("Calling ElmerGrid: " + " ".join(map(str, cmd_elmergrid)))
        elmergrid = subprocess.Popen(
            cmd_elmergrid, stdout=subprocess.PIPE, stderr=subprocess.PIPE
        )
        (stdout, stderr) = elmergrid.communicate()
        elmergrid.wait()
        self.get_logger().info(stdout.decode("UTF-8"))
        if elmergrid.returncode != 0:
            self.get_logger().info("ElmerGrid [Error]: " + stderr.decode("UTF-8"))
            return False
        elmergrid.terminate()
        self.get_logger().info("ElmerGrid call complete!")

        return True
    from os.path import join

    from meshio import read
    from numpy import append as np_append
    from numpy import arange

    from ....Classes.Data1D import Data1D
    from ....Classes.DataTime import DataTime
    from ....Classes.MeshSolution import MeshSolution
    from ....Classes.MeshVTK import MeshVTK
    from ....Classes.Norm_ref import Norm_ref
    from ....Classes.SolutionData import SolutionData
    from ....Classes.SolutionVector import SolutionVector
    from ....Classes.VectorField import VectorField


    def get_meshsolution(self, output):
        """Build the MeshSolution objects from the FEA outputs.

        Parameters
        ----------
        self : MagElmer
            a MagElmer object
        output: Output
            An Output object

        Returns
        -------
        meshsol: MeshSolution
            a MeshSolution object with Elmer outputs at every time step
        """
        project_name = self.get_path_save_fea(output)
        elmermesh_folder = project_name
        meshsol = MeshSolution(label="Elmer MagnetoDynamics")
        if not self.is_get_mesh or not self.is_save_FEA:
            self.get_logger().info("MagElmer: MeshSolution is not stored by request.")
            return False

        meshvtk = MeshVTK(path=elmermesh_folder, name="step_t0002", format="vtu")
        meshsol.mesh = meshvtk

        result_filename = join(elmermesh_folder, "step_t0002.vtu")
        meshsolvtu = read(result_filename)
        # pt_data = meshsolvtu.point_data
        cell_data = meshsolvtu.cell_data

        # indices = arange(meshsolvtu.points.shape[0])
        indices = arange(
            meshsolvtu.cells[0].data.shape[0] + meshsolvtu.cells[1].data.shape[0]
        )

        Indices = Data1D(name="indice", values=indices, is_components=True)
        # store_dict = {
        #     "magnetic vector potential": {
        #         "name": "Magnetic Vector Potential A",
        #         "unit": "Wb",
        #         "symbol": "A",
        #         "norm": 1,
        #     },
        #     "magnetic flux density": {
        #         "name": "Magnetic Flux Density B",
        #         "unit": "T",
        #         "symbol": "B",
        #         "norm": 1,
        #     },
        #     "magnetic field strength": {
        #         "name": "Magnetic Field H",
        #         "unit": "A/m",
        #         "symbol": "H",
        #         "norm": 1,
        #     },
        #     "current density": {
        #         "name": "Current Density J",
        #         "unit": "A/mm2",
        #         "symbol": "J",
        #         "norm": 1,
        #     }
        # }
        store_dict = {
            "magnetic flux density e": {
                "name": "Magnetic Flux Density B",
                "unit": "T",
                "symbol": "B",
                "norm": 1,
            },
            "magnetic vector potential e": {
                "name": "Magnetic Vector Potential A",
                "unit": "Wb",
                "symbol": "A",
                "norm": 1,
            },
            "magnetic field strength e": {
                "name": "Magnetic Field H",
                "unit": "A/m",
                "symbol": "H",
                "norm": 1,
            },
            "current density e": {
                "name": "Current Density J",
                "unit": "A/mm2",
                "symbol": "J",
                "norm": 1,
            },
        }
        comp_ext = ["x", "y", "z"]
        sol_dict = dict()
        # for key, value in pt_data.items():
        for key, value in cell_data.items():
            if key in store_dict:
                # siz = value.shape[1]
                siz = value[0].shape[1]
                if siz > 3:
                    print("Some Message")
                    siz = 3
                components = []
                comp_name = []
                values = np_append(value[0], value[1], axis=0)
                for i in range(siz):
                    if siz == 1:
                        ext = ""
                    else:
                        ext = comp_ext[i]

                    data = DataTime(
                        name=store_dict[key]["name"] + ext,
                        unit=store_dict[key]["unit"],
                        symbol=store_dict[key]["symbol"] + ext,
                        axes=[Indices],
                        # values=value[:, i],
                        values=values[:, i],
                        normalizations={"ref": Norm_ref(ref=store_dict[key]["norm"])},
                    )

                    components.append(data)
                    comp_name.append("comp_" + ext)

                if siz == 1:
                    field = components[0]
                    sol_dict[store_dict[key]["symbol"]] = SolutionData(
                        field=field,
                        # type_element="point",
                        type_element="triangle",
                        label=store_dict[key]["symbol"],
                    )
                else:
                    comps = {}
                    for i in range(siz):
                        comps[comp_name[i]] = components[i]
                    field = VectorField(
                        name=store_dict[key]["name"],
                        symbol=store_dict[key]["symbol"],
                        components=comps,
                    )
                    sol_dict[store_dict[key]["symbol"]] = SolutionVector(
                        field=field,
                        # type_element="point",
                        type_element="triangle",
                        label=store_dict[key]["symbol"],
                    )

        meshsol.solution_dict = sol_dict
        output.mag.meshsolution = meshsol

        return True
    # -*- coding: utf-8 -*-

    import os
    from os.path import join, isdir


    def get_path_save(self, output):
        """Return the path to save the Elmer simulation

        Parameters
        ----------
        self : MagElmer
            a MagElmer object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the Elmer simulation

        """
        path_res = output.get_path_result()

        save_dir = join(path_res, "Elmer")
        if not os.path.exists(save_dir):
            os.makedirs(save_dir)

        return save_dir
