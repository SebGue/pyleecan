    from numpy import array, unique
    from numpy import mean as np_mean
    from ....Classes.Data1D import Data1D

    from ....Classes.MeshSolution import MeshSolution
    from ....Functions.MeshSolution.build_solution_data import build_solution_data
    from ....Functions.MeshSolution.build_solution_vector import build_solution_vector


    def build_meshsolution(
        self, out_dict, axes_dict, B_elem, H_elem, mu_elem, A_node, meshFEMM, groups, A_elem
    ):
        """Build meshsolution dict from FEMM results.
        The meshsolution dict contains meshsolution for stator and rotor frame with their respective time periodicity.

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        out_dict: dict
            Dict containing the magnetic quantities resulting from FEMM calculations
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        B_elem: ndarray
            3D Magnetic flux density for each element (Nelem, 3) [T]
        H_elem : ndarray
            3D Magnetic field for each element (Nelem, 3) [A/m]
        mu_elem : ndarray
            Magnetic relative permeability for each element (Nelem,1) []
        A_node : ndarray
            Magnetic Vector Potential for each node (Nnode,1) []
        mesh: MeshMat
            Object containing magnetic mesh
        groups: dict
            Dict whose values are group label and values are array of indices of related elements
        A_elem : ndarray
            Magnetic Vector Potential for each elem (Nelem,1) []

        """

        machine = self.parent.machine

        # Get the angular symmetry factor
        sym, is_antiper_a = axes_dict["angle"].get_periodicity()

        # Separate stator and rotor elements
        list_elem_R = []
        list_elem_S = []
        for name, ind in list(groups.items()):
            if "stator" in name:
                list_elem_S.extend(ind)
            elif "rotor" in name:
                list_elem_R.extend(ind)
            elif "airgap" in name:
                if self.Rag_enforced is not None:
                    # Take enforced value
                    Rag = self.Rag_enforced
                else:
                    Rag = machine.comp_Rgap_mec()
                # Separate airgap belonging to rotor and airgap belonging to stator
                elem_ag_coords = meshFEMM.get_element_coordinate(element_indices=ind)[
                    "triangle"
                ]
                elem_ag_centers = np_mean(elem_ag_coords, axis=1)
                elem_ag_dist = elem_ag_centers[:, 0] ** 2 + elem_ag_centers[:, 1] ** 2
                if machine.rotor.is_internal:
                    is_elem_ag_R = elem_ag_dist < Rag**2
                else:
                    is_elem_ag_R = elem_ag_dist > Rag**2
                list_elem_ag_R = array(ind)[is_elem_ag_R].tolist()
                list_elem_ag_S = array(ind)[~is_elem_ag_R].tolist()
                if len(list_elem_ag_R) > 0:
                    list_elem_R.extend(list_elem_ag_R)
                    groups[name + "_R"] = list_elem_ag_R
                if len(list_elem_ag_S) > 0:
                    list_elem_S.extend(list_elem_ag_S)
                    groups[name + "_S"] = list_elem_ag_S
        list_elem_R = unique(list_elem_R).tolist()
        list_elem_S = unique(list_elem_S).tolist()

        # Define axes
        meshFEMM.sym = sym
        meshFEMM.is_antiper_a = is_antiper_a

        Indice_Element = Data1D(
            name="indice",
            values=array(meshFEMM.element_dict["triangle"].indice),
            is_components=True,
            is_overlay=False,
        )

        Indice_Element_R = Data1D(
            name="indice",
            values=list_elem_R,
            is_components=True,
            is_overlay=False,
        )
        if "time_R" in axes_dict:
            time_R = axes_dict["time_R"].copy()
        else:
            time_R = axes_dict["time"].copy()
        axis_list_R = [time_R, Indice_Element_R]

        Indice_Element_S = Data1D(
            name="indice",
            values=list_elem_S,
            is_components=True,
            is_overlay=False,
        )
        if "time_S" in axes_dict:
            time_S = axes_dict["time_S"].copy()
        else:
            time_S = axes_dict["time"].copy()
        axis_list = [time_S, Indice_Element_S]

        # Store element values in stator frame
        # Reduce mesh quantities to original number of time steps
        Nt_S = time_S.get_length(is_smallestperiod=True)
        B_sol = build_solution_vector(
            field=B_elem[:Nt_S, list_elem_S, None, :],  # quick fix for slice issue
            axis_list=axis_list,
            name="Magnetic Flux Density",
            symbol="B",
            unit="T",
        )
        Ae_sol = build_solution_data(
            field=A_elem[:Nt_S, list_elem_S, None],
            axis_list=axis_list,
            name="Magnetic Potential Vector (per element)",
            symbol="A_z^{element}",
            unit="Wb/m",
        )

        # Store element values in rotor frame
        B_sol_R = build_solution_vector(
            field=B_elem[:, list_elem_R, None, :],  # quick fix for slice issue
            axis_list=axis_list_R,
            name="Magnetic Flux Density",
            symbol="B",
            unit="T",
        )
        Ae_sol_R = build_solution_data(
            field=A_elem[:, list_elem_R, None],
            axis_list=axis_list_R,
            name="Magnetic Potential Vector (per element)",
            symbol="A_z^{element}",
            unit="Wb/m",
        )

        if self.type_meshsolution == 1:
            # Only store element flux density B and element vector potential Ae

            # Build solution vector/data dicts
            solution_dict = {
                solution.label + "_S": solution for solution in [B_sol, Ae_sol]
            }

            for solution in [B_sol_R, Ae_sol_R]:
                solution_dict[solution.label + "_R"] = solution

        elif self.type_meshsolution == 0:
            Indice_Node = Data1D(
                name="indice",
                values=array(meshFEMM.node.indice),
                is_components=True,
                is_overlay=False,
            )

            H_sol = build_solution_vector(
                field=H_elem[:Nt_S, list_elem_S, None, :],
                axis_list=axis_list,
                name="Magnetic Field",
                symbol="H",
                unit="A/m",
            )
            mu_sol = build_solution_data(
                field=mu_elem[:Nt_S, list_elem_S, None],
                axis_list=axis_list,
                name="Magnetic Permeability",
                symbol="\\mu",
                unit="H/m",
            )

            H_sol_R = build_solution_vector(
                field=H_elem[:, list_elem_R, None, :],
                axis_list=axis_list_R,
                name="Magnetic Field",
                symbol="H",
                unit="A/m",
            )
            mu_sol_R = build_solution_data(
                field=mu_elem[:, list_elem_R, None],
                axis_list=axis_list_R,
                name="Magnetic Permeability",
                symbol="\\mu",
                unit="H/m",
            )

            # Store nodal MVP in all motor (separate rotor and stator values)
            elem_con = meshFEMM.element_dict["triangle"].connectivity
            indice_node_S = unique(elem_con[list_elem_S, :].flatten()).astype(int)
            indice_node_R = unique(elem_con[list_elem_R, :].flatten()).astype(int)

            Indice_Node_S = Data1D(name="indice", values=indice_node_S, is_components=True)
            Indice_Node_R = Data1D(name="indice", values=indice_node_R, is_components=True)

            axis_list_node_S = [time_S, Indice_Node_S]
            axis_list_node_R = [time_R, Indice_Node_R]

            An_sol_S = build_solution_data(
                field=A_node[:Nt_S, indice_node_S],
                axis_list=axis_list_node_S,
                name="Magnetic Potential Vector (nodal)",
                symbol="A_z",
                unit="Wb/m",
                type_element="node",
            )

            An_sol_R = build_solution_data(
                field=A_node[:, indice_node_R],
                axis_list=axis_list_node_R,
                name="Magnetic Potential Vector (nodal)",
                symbol="A_z",
                unit="Wb/m",
                type_element="node",
            )

            # Build solution vector dicts
            solution_dict = {
                solution.label + "_S": solution
                for solution in [B_sol, H_sol, mu_sol, Ae_sol, An_sol_S]
            }

            for solution in [B_sol_R, H_sol_R, mu_sol_R, Ae_sol_R, An_sol_R]:
                solution_dict[solution.label + "_R"] = solution

            # Store node indices axes in axes_dict
            axes_dict["indice_node"] = Indice_Node
            axes_dict["indice_node_S"] = Indice_Node_S
            axes_dict["indice_node_R"] = Indice_Node_R

        # Build meshsolutions dict for stator and rotor frame
        meshsolution = MeshSolution(
            label="FEMM 2D Magnetostatic",
            mesh=meshFEMM,
            solution_dict=solution_dict,
            dimension=2,
            group=groups,
        )

        # Store element indices axes in axes_dict
        axes_dict["indice_element"] = Indice_Element
        axes_dict["indice_element_S"] = Indice_Element_S
        axes_dict["indice_element_R"] = Indice_Element_R

        # Store meshsolution dict in out_dict
        out_dict["meshsolution"] = meshsolution
    from numpy import append, concatenate
    from ....Classes.Data1D import Data1D

    from ....Classes.MeshSolution import MeshSolution
    from ....Functions.MeshSolution.build_solution_data import build_solution_data
    from ....Functions.MeshSolution.build_solution_vector import build_solution_vector


    def build_MS_sliced(self, MS_sliced, MS, axes_dict, Nslices, ii):
        """Build and solve FEMM model to calculate and store magnetic quantities

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object
        axes_dict: {Data}
            Dict of axes used for magnetic calculation
        delta_xy: ndarray
            Rotor center position function of time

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

        solution_dict = {}

        for key, solution in MS_sliced.items():
            # Define axis
            name, _ = solution.get_axes_list()

            if hasattr(solution.field, "components"):
                comp_x = solution.field.components["comp_x"]
                field_x = comp_x.values
                comp_y = solution.field.components["comp_y"]
                field_y = comp_y.values
                field = concatenate((field_x[..., None], field_y[..., None]), axis=-1)

                axes_list = comp_x.axes

                new_solution = MS[key]
                new_comp_x = new_solution.field.components["comp_x"]
                new_field_x = new_comp_x.values
                new_comp_y = new_solution.field.components["comp_y"]
                new_field_y = new_comp_y.values
                new_field = concatenate(
                    (new_field_x[..., None], new_field_y[..., None]), axis=-1
                )
            else:
                data = solution.field
                axes_list = data.axes
                field = data.values

                new_solution = MS[key]
                new_field = new_solution.field.values

            if "z" in name:
                axis_slice = axes_list[2].copy()
                axis_slice.values = append(axis_slice.values, ii)
                new_field = concatenate((field, new_field[:, :, None]), axis=2)
            else:
                axis_slice = Data1D(name="z", values=[ii - 1, ii])
                new_field = concatenate((field[:, :, None], new_field[:, :, None]), axis=2)

            if ii == Nslices:
                axis_slice = axes_dict["z"]

            new_axis_list = [axes_list[0], axes_list[1], axis_slice]

            if hasattr(solution.field, "components"):
                new_sol = build_solution_vector(
                    field=new_field,
                    axis_list=new_axis_list,
                    name=comp_x.name,
                    symbol=solution.field.symbol,
                    unit=comp_x.unit,
                    type_element=solution.type_element,
                )
            else:
                new_sol = build_solution_data(
                    field=new_field,
                    axis_list=new_axis_list,
                    name=data.name,
                    symbol=data.symbol,
                    unit=data.unit,
                    type_element=solution.type_element,
                )

            solution_dict[key] = new_sol

        MS_sliced_new = MeshSolution(
            solution_dict=solution_dict,
            label=MS_sliced.label,
            mesh=MS_sliced.mesh,
            group=MS_sliced.group,
            dimension=2,
        )

        return MS_sliced_new
