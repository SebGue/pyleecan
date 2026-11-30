    # -*- coding: utf-8 -*-

    import numpy as np

    from ....Classes.ElementMat import ElementMat
    from ....Classes.MeshMat import MeshMat
    from ....Classes.NodeMat import NodeMat


    def get_group(self, group_names):
        """Return all attributes of a MeshSolution object with only the elements, nodes
        and corresponding solutions of the group.

        Parameters
        ----------
        self : MeshSolution
            an MeshSolution object
        group_name : [str]
            list of the name of the group(s) (e.g. ["stator"])

        Returns
        -------
        meshsol_grp: MeshSolution
            a new MeshSolution object which is subpart of self
        """

        dimension = self.dimension

        group_indices = list()
        meshsolution_label = ""
        is_interface = False

        # 1) get the indices of all targeted element corresponding to group(s)
        sep_list = list()
        if isinstance(group_names, list):
            for grp in group_names:
                if grp == "/":
                    # The groups before and after "/" are stored in different lists
                    # to perform the interface.
                    is_interface = True
                    group_indices_init = group_indices.copy()
                    group_indices = list()
                    sep_list.append(group_indices_init)
                else:
                    group_indices.extend(self.group[grp])
                    meshsolution_label += f"{grp}_"
        elif isinstance(group_names, str):
            if group_names not in self.group:
                raise KeyError(
                    group_names
                    + " group doesn't exist (available groups: "
                    + str(list(self.group.keys()))
                    + ")"
                )
            group_indices.extend(self.group[group_names])
            meshsolution_label += group_names

        sep_list.append(np.sort(group_indices))

        # 2) extract the corresponding connectivity and create a new mesh
        mesh_init = self.mesh
        mesh_list = list()
        for sep in sep_list:
            connect_dict, nb_element, indice_dict = mesh_init.get_element(sep)

            node_indice = list()
            mesh_new = MeshMat(
                _is_renum=True, sym=mesh_init.sym, is_antiper_a=mesh_init.is_antiper_a
            )
            for key in connect_dict:
                node_indice.extend(np.unique(connect_dict[key]))
                mesh_new.element_dict[key] = ElementMat(
                    connectivity=connect_dict[key],
                    nb_element=len(connect_dict[key]),
                    nb_node_per_element=mesh_init.element_dict[key].nb_node_per_element,
                    indice=indice_dict[key],
                    ref_element=mesh_init.element_dict[key].ref_element,
                    gauss_point=mesh_init.element_dict[key].gauss_point,
                    scalar_product=mesh_init.element_dict[key].scalar_product,
                )
            node_indice = np.unique(node_indice)

            mesh_new.node = NodeMat(init_dict=mesh_init.node.as_dict())

            mesh_list.append(mesh_new)

        # 3) if interface, create the corresponding new mesh (e.g. with triangle mesh,
        #    it creates only segment elements)
        if is_interface:
            mesh_interface = mesh_list[0].interface(mesh_list[1])
            connect_interface, *_ = mesh_interface.get_element()

            node_indice_interf = []
            for key in connect_interface:
                node_indice_interf.extend(np.unique(connect_interface[key]))

            node_indice = np.unique(node_indice_interf)

        # 4) select the corresponding solutions
        solution_dict = {}
        for key, solution in self.items():
            type_element_sol = solution.type_element

            new_sol = None
            if type_element_sol == "node":
                new_sol = solution.get_solution(indice=node_indice.tolist())
            elif not is_interface:  # Interface is only available for node solution.
                new_sol = solution.get_solution(indice=indice_dict[type_element_sol])

            if new_sol is not None:
                solution_dict[key] = new_sol

        # 5) Create the corresponding MeshSolution object
        if is_interface:
            mesh_interface.clear_node()
            mesh = mesh_interface
        else:
            mesh_new.clear_node()
            mesh = mesh_new

        meshsol_grp = self.copy()
        meshsol_grp.label = meshsolution_label
        meshsol_grp.mesh = mesh
        meshsol_grp.solution_dict = solution_dict
        meshsol_grp.dimension = dimension
        meshsol_grp.group = self.group

        return meshsol_grp
    from ....Classes.SolutionVector import SolutionVector
    from ....Classes.MeshVTK import MeshVTK


    def get_mesh_field_pv(
        self,
        *args,
        label=None,
        indices=None,
        is_surf=False,
        is_radial=False,
        is_center=False,
        is_normal=False,
        field_name=None,
        itimefreq=0,
    ):
        """Return the mesh and field adapted to pyvista plots.

        Parameters
        ----------
        self : MeshSolution
            an MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            label of the solution
        indices : list
            list of indices
        is_radial : bool
            radial component only
        is_center : bool
            field at element centers
        field_name : str
            label of the field to return
        itimefreq : int
            if the field depends has a time/freqs axis, return the timefreq-th slice.

        Returns
        -------
        mesh_pv: vtk.vtkPointSet
            a pyvista mesh object
        field : ndarray
            an extracted field
        field_name : str
            name of the extracted field (useful if not specified as input)

        """

        new_mesh = self.mesh.copy()

        if not isinstance(new_mesh, MeshVTK):
            new_mesh.renum()

        mesh_pv = new_mesh.get_mesh_pv()

        solution = self.get_solution(
            label=label,
        )

        args_list = list()
        if len(args) > 0:
            for a in args:
                args_list.append(a)
        args_list.append("indice")
        if isinstance(solution, SolutionVector):
            args_list.append("components")

        field = self.get_field(
            *args_list,
            label=label,
            indices=indices,
            is_surf=is_surf,
            is_radial=is_radial,
            is_center=is_center,
            is_normal=is_normal,
        )

        if field_name is None:
            field_name = label if label is not None else "Field"

        return mesh_pv, field, field_name
    # -*- coding: utf-8 -*-
    from typing import Optional

    from ....Classes.Solution import Solution


    def get_solution(self, label: Optional[str] = None) -> Solution:
        """Return the solution corresponding to label or the first solution by default.

        Parameters
        ----------
        self : MeshSolution
            an MeshSolution object
        label : str
            solution label

        Returns
        -------
        solution: Solution
            a Solution object

        """

        # Return first solution
        if label is None:
            return next(iter(self.values()))

        # Search for the desired solution
        try:
            return self[label]
        except KeyError:
            raise KeyError(
                f'Wrong solution label "{label}", please use one of the following values: {list(self.keys())}.'
            )
    from collections.abc import ItemsView


    def items(self) -> ItemsView:
        """Return the keys and values of the solution_dict

        Returns
        -------
        _type_
            _description_
        """
        return self.solution_dict.items()
    from collections.abc import KeysView


    def keys(self) -> KeysView:
        """Return the keys of the solution_dict

        Returns
        -------
        _type_
            _description_
        """
        return self.solution_dict.keys()
    def perm_coord(
        self,
        perm_coord_list=[0, 1, 2],
    ):
        """Permute coordinates of Mesh Solution in place

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        perm_coord_list : list
            list of the coordinates to be permuted

        """
        len_perm_coord_list = len(perm_coord_list)

        # swap mesh solution
        for solution in self.values():
            # swap modal shapes
            meshsol_field = solution.field
            if len_perm_coord_list != meshsol_field.shape[-1]:
                raise ValueError(
                    f"Wrong permutation list size, expected {meshsol_field.shape[-1]}, got {len_perm_coord_list}."
                )
            meshsol_field = meshsol_field[..., perm_coord_list]
            solution.field = meshsol_field

        # swap mesh VTK
        self.mesh = self.mesh.perm_coord(perm_coord_list=perm_coord_list)
    # -*- coding: utf-8 -*-


    from numpy import exp, linspace
    from numpy import max as np_max
    from numpy import min as np_min
    from numpy import pi, real

    from ....definitions import config_dict
    from ....Functions.Plot.Pyvista.configure_plot import configure_plot
    from ....Functions.Plot.Pyvista.plot_mesh_field import plot_mesh_field

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]
    FONT_FAMILY_PYVISTA = config_dict["PLOT"]["FONT_FAMILY_PYVISTA"]


    def plot_contour(
        self,
        *args,
        label=None,
        indices=None,
        is_surf=False,
        is_radial=False,
        is_center=False,
        clim=None,
        field_name=None,
        save_path=None,
        is_show_fig=True,
        win_title=None,
        is_animated=False,
        title="",
        pv_plotter=None,
        colormap=COLOR_MAP
    ):
        """Plot the contour of a field on a mesh using pyvista plotter.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            a label
        indices : list
            list of the points to extract (optional)
        is_surf : bool
            field over outer surface
        is_radial : bool
            radial component only
        is_center : bool
            field at element-centers
        clim : list
            a list of 2 elements for the limits of the colorbar
        field_name : str
            title of the field to display on plot
        save_path : str
            path to save the figure
        is_show_fig : bool
            To call show at the end of the method
        win_title : str
            Name of the window
        is_animated : bool
            True to animate magnetic flux density
        title : str
            Name of the figure
        pv_plotter : pyvista.BasePlotter
            Pyvista plotter
        colormap : str
            Name of the colormap to use (default is from config_dict)

        Returns
        -------

        """

        # Init figure
        if pv_plotter is None:
            if title != "" and win_title == "":
                win_title = title
            elif win_title != "" and title == "":
                title = win_title

            pv_plotter, sargs = configure_plot(pv_plotter=pv_plotter, win_title=win_title)

            pv_plotter.add_text(
                title,
                position="upper_edge",
                color="black",
                font_size=10,
                font=FONT_FAMILY_PYVISTA,
            )

        # Get the mesh_pv and field
        mesh_pv, field, field_name = self.get_mesh_field_pv(
            *args,
            label=label,
            indices=indices,
            is_surf=is_surf,
            is_radial=is_radial,
            is_center=is_center,
            field_name=field_name,
        )

        # Add field to mesh
        # if is_surf:
        #     surf = mesh_pv.get_surf(indices=indices)
        #     surf[field_name] = real(field)
        #     mesh_field = surf
        # else:
        #     mesh_pv[field_name] = real(field)
        #     mesh_field = mesh_pv
        if clim is None:
            clim = [np_min(real(field)), np_max(real(field))]
            if abs((clim[1] - clim[0]) / clim[1]) < 0.01:
                clim[0] = -abs(clim[1])
                clim[1] = abs(clim[1])

        plot_mesh_field(
            pv_plotter,
            sargs,
            field_name,
            clim=clim,
            mesh_pv=mesh_pv,
            field=field,
            colormap=colormap,
        )

        if self.dimension:
            # 2D view
            pv_plotter.view_xy()

        ###########
        # Internal animation (cannot be combined with other plots)
        if is_animated:
            pv_plotter.add_text(
                'Adjust 3D view and press "Q"',
                position="lower_edge",
                color="gray",
                font_size=10,
                font="arial",
            )
            pv_plotter.show(auto_close=False)

            pv_plotter.open_gif(save_path)
            pv_plotter.clear()

            if len(args) == 0 or "time" in args:
                mesh_pv_B, field_B, field_name_B = self.get_mesh_field_pv("time")
                nframe = len(field_B)
                is_time = True
            else:
                nframe = 25
                mesh_pv_B, field_B, field_name_B = self.get_mesh_field_pv(args)
                is_time = False
                t = linspace(0.0, 1.0, nframe + 1)[:nframe]

            for i in range(nframe):
                # Compute colorbar boundaries

                if is_time:
                    field = field_B[i, :]
                    phase = 1
                else:
                    field = field_B
                    phase = exp(1j * 2 * pi * t[i])
                # Compute pyvista object
                plot_mesh_field(
                    pv_plotter,
                    sargs,
                    field_name_B,
                    clim=clim,
                    mesh_pv=mesh_pv_B,
                    field=field,
                    phase=phase,
                )

                pv_plotter.add_text(
                    title,
                    position="upper_edge",
                    color="black",
                    font_size=10,
                    font="arial",
                )
                pv_plotter.write_frame()
                pv_plotter.clear()
            pv_plotter.close()

        else:
            # Save figure
            if save_path is None and is_show_fig:
                pv_plotter.show()
            elif save_path is not None:
                pv_plotter.show(interactive=False, screenshot=save_path)
        ############################################

        # if save_path is None and is_show_fig:
        #     pv_plotter.show()
        # elif save_path is not None:
        #     pv_plotter.show(interactive=False, screenshot=save_path)
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import exp, linspace
    from numpy import max as np_max
    from numpy import min as np_min
    from numpy import pi, real

    from ....Classes.MeshVTK import MeshVTK
    from ....definitions import config_dict
    from ....Functions.Plot.Pyvista.configure_plot import configure_plot
    from ....Functions.Plot.Pyvista.plot_surf_deflection import plot_surf_deflection

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]
    FONT_FAMILY_PYVISTA = config_dict["PLOT"]["FONT_FAMILY_PYVISTA"]


    def plot_deflection(
        self,
        *args,
        label=None,
        indices=None,
        clim=None,
        factor=None,
        field_name=None,
        save_path=None,
        title="",
        win_title="",
        is_surf=True,
        is_show_fig=True,
        pv_plotter=None,
        sargs=None,
        is_animated=False,
        phase=1,
        is_return_plot_args=False,
    ):
        """Plot the operational deflection shape using pyvista plotter.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        label : str
            solution label
        indices : list
            list of the points to extract (optional)
        clim : list
            a list of 2 elements for the limits of the colorbar
        factor : float
            factor to multiply vector field
        field_name : str
            title of the field to display on plot
        is_show_fig : bool
            To call show at the end of the method
        pv_plotter=None,
        meshsol_list=[],
        plot_list=[],

        Returns
        -------
        """
        # Init figure
        if pv_plotter is None:
            if title != "" and win_title == "":
                win_title = title
            elif win_title != "" and title == "":
                title = win_title

            pv_plotter, sargs = configure_plot(pv_plotter=pv_plotter, win_title=win_title)

            pv_plotter.add_text(
                title,
                position="upper_edge",
                color="black",
                font_size=10,
                font=FONT_FAMILY_PYVISTA,
            )

        # Get deflection
        vect_field, field_normal_amp, field_name, mesh_pv = self.get_deflection(
            *args,
            label=label,
            indices=indices,
            field_name=field_name,
        )

        # Compute colorbar boundaries
        if clim is None:
            clim = [np_min(real(field_normal_amp)), np_max(real(field_normal_amp))]
            if (clim[1] - clim[0]) / clim[1] < 0.01:
                clim[0] = -abs(clim[1])
                clim[1] = abs(clim[1])

        # Compute deformation factor
        if factor is None:
            factor = 0.2 * np_max(np_abs(mesh_pv.bounds)) / np_max(np_abs(vect_field))

        field_name += (
            " \n(x " + format(factor, ".3g") + " [" + self.get_solution().unit + "])"
        )

        # # Plot mesh only
        # pv_plotter.add_mesh(
        #     mesh_pv, color="grey", opacity=0.7, show_edges=True, edge_color="white"
        # )

        # Extract surface
        mesh = MeshVTK(mesh=mesh_pv, is_pyvista_mesh=True)
        if is_surf:
            surf_pv = mesh.get_surf()
        else:
            surf_pv = mesh.get_mesh_pv()

        # Plot deflection surface
        plot_surf_deflection(
            surf_pv=surf_pv,
            vect_field=vect_field,
            field=field_normal_amp,
            field_name=field_name,
            pv_plotter=pv_plotter,
            sargs=sargs,
            clim=clim,
            factor=factor,
            phase=phase,
        )

        # Internal animation (cannot be combined with other plots)
        if is_animated:
            pv_plotter.add_text(
                'Adjust 3D view and press "Q"',
                position="lower_edge",
                color="gray",
                font_size=10,
                font=FONT_FAMILY_PYVISTA,
            )
            pv_plotter.show(auto_close=False)

            nframe = 25
            pv_plotter.open_gif(save_path)
            pv_plotter.clear()
            for t in linspace(0.0, 1.0, nframe, endpoint=False):
                phase = exp(1j * 2 * pi * t)

                # Compute pyvista object
                plot_surf_deflection(
                    surf_pv=surf_pv,
                    vect_field=vect_field,
                    field=field_normal_amp,
                    field_name=field_name,
                    pv_plotter=pv_plotter,
                    sargs=sargs,
                    clim=clim,
                    factor=factor,
                    phase=phase,
                )

                pv_plotter.add_text(
                    title,
                    position="upper_edge",
                    color="black",
                    font_size=10,
                    font=FONT_FAMILY_PYVISTA,
                )
                pv_plotter.write_frame()
                pv_plotter.clear()

            pv_plotter.close()

        else:
            # Save figure
            if save_path is None and is_show_fig:
                pv_plotter.show()
            elif save_path is not None:
                pv_plotter.show(interactive=False, screenshot=save_path)

        if is_return_plot_args:
            return (
                pv_plotter,
                sargs,
                surf_pv,
                vect_field,
                field_normal_amp,
                field_name,
                clim,
                factor,
                phase,
            )
        else:
            return pv_plotter
