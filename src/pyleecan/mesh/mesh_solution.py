    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import exp, linspace
    from numpy import max as np_max
    from numpy import pi

    from ....definitions import config_dict
    from ....Functions.Plot.Pyvista.configure_plot import configure_plot
    from ....Functions.Plot.Pyvista.plot_glyph_pv import plot_glyph_pv

    FONT_FAMILY_PYVISTA = config_dict["PLOT"]["FONT_FAMILY_PYVISTA"]


    def plot_glyph(
        self,
        *args,
        label=None,
        indices=None,
        factor=None,
        field_name=None,
        save_path=None,
        is_point_arrow=False,
        is_show_fig=True,
        pv_plotter=None,
        win_title="",
        title="",
        is_animated=False,
        phase=1,
        is_return_plot_args=False,
    ):
        """Plot the vector field as a glyph (or quiver) over the mesh.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        *args: list of strings
            List of axes requested by the user, their units and values (optional)
        label : str
            label of the solution to plot
        indices : list
            list of the points to extract (optional)
        clim : list
            a list of 2 elements for the limits of the colorbar
        factor : float
            factor to multiply vector field
        field_name : str
            title of the field to display on plot
        save_path : str
            path to save the plot into an image
        is_point_arrow : bool
            to plot a nodal field (point-wise solution required)
        pv_plotter : pyvista
            a pyvista object
        enforced_mesh : Mesh
            enforced Mesh object


        Returns
        -------
        """
        # Init figure
        if pv_plotter is None:
            if title != "" and win_title == "":
                win_title = title
            elif win_title != "" and title == "":
                title = win_title

            pv_plotter, _ = configure_plot(pv_plotter=pv_plotter, win_title=win_title)

            pv_plotter.add_text(
                title,
                position="upper_edge",
                color="black",
                font_size=10,
                font=FONT_FAMILY_PYVISTA,
            )

        # Get glyph field
        vect_field, field_name, mesh_pv, is_2D = self.get_glyph(
            *args,
            label=label,
            indices=indices,
            field_name=field_name,
        )

        # Compute factor
        if factor is None:
            factor = 0.2 * np_max(np_abs(mesh_pv.bounds)) / np_max(np_abs(vect_field))

        # Plot mesh
        pv_plotter.add_mesh(
            mesh_pv, color="grey", opacity=0.7, show_edges=True, edge_color="white"
        )

        # Add field to mesh
        plot_glyph_pv(
            pv_plotter=pv_plotter,
            mesh_pv=mesh_pv,
            vect_field=vect_field,
            is_point_arrow=is_point_arrow,
            factor=factor,
            phase=phase,
        )

        if is_2D:
            pv_plotter.view_xy()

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

                pv_plotter.add_mesh(
                    mesh_pv,
                    color="grey",
                    opacity=0.7,
                    show_edges=True,
                    edge_color="white",
                )

                # Compute pyvista object
                plot_glyph_pv(
                    pv_plotter=pv_plotter,
                    mesh_pv=mesh_pv,
                    vect_field=vect_field,
                    is_point_arrow=is_point_arrow,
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
            if save_path is None and is_show_fig:
                pv_plotter.show()
            elif save_path is not None:
                pv_plotter.show(interactive=False, screenshot=save_path)

        if is_return_plot_args:
            return pv_plotter, mesh_pv, vect_field, is_point_arrow, factor, phase
        else:
            return pv_plotter
    # -*- coding: utf-8 -*-

    from ....Classes.MeshMat import MeshMat
    from ....Functions.Plot.Pyvista.configure_plot import configure_plot


    def plot_mesh(
        self,
        pv_plotter=None,
        indices=None,
        save_path=None,
        is_show_axes=False,
        is_show_fig=True,
        is_show_grid=False,
        win_title=None,
    ):
        """Plot the mesh using pyvista plotter.

        Parameters
        ----------
        self : MeshSolution
            a MeshSolution object
        pv_plotter : a pyvista(qt) object, optional
            a pyvista object which will be used for the plot
        indices : list
            list of the nodes to extract (optional)
        save_path : str
            Path to a file where to save the figure
        is_show_axes : bool
            True to show axes
        is_show_fig : bool
            To call show at the end of the method
        is_show_grid : bool
            True to show grid
        win_title : str
            To set the name of the plot window

        Returns
        -------
        """

        if pv_plotter is None:
            pv_plotter, _ = configure_plot(
                pv_plotter=pv_plotter, win_title=win_title, is_show_axes=is_show_axes
            )
        else:
            is_show_fig = False

        # Get the mesh
        mesh_obj = self.mesh
        if isinstance(mesh_obj, MeshMat):
            new_mesh = mesh_obj.copy()
            new_mesh.renum()
            mesh = new_mesh.get_mesh_pv(indices=indices)
        else:
            mesh = mesh_obj.get_mesh_pv(indices=indices)

        pv_plotter.add_mesh(
            mesh,
            color="grey",
            opacity=1,
            show_edges=True,
            edge_color="white",
            line_width=1,
        )

        if is_show_grid:
            pv_plotter.show_grid()
        if self.dimension == 2:
            # 2D view
            pv_plotter.view_xy()
        else:
            # isometric view with z towards left
            pv_plotter.view_isometric()
            pv_plotter.camera_position = [
                pv_plotter.camera_position[0],
                (
                    pv_plotter.camera_position[1][0],
                    pv_plotter.camera_position[1][2],
                    pv_plotter.camera_position[1][0],
                ),
                (
                    pv_plotter.camera_position[2][1],
                    pv_plotter.camera_position[2][2],
                    pv_plotter.camera_position[2][0],
                ),
            ]
        if save_path is None and is_show_fig:
            pv_plotter.show()
        elif save_path is not None:  # and is_show_fig:
            pv_plotter.show(interactive=False, screenshot=save_path)

        return pv_plotter
    from typing import Optional

    from pyleecan.Classes.Solution import Solution


    def pop_solution(self, label: str) -> Solution:
        """Pop a solution from its solution_dict

        Parameters
        ----------
        solution : Solution
            solution to add
        label : Optional[str], optional
            label of the solution, by default ""

        Raises
        ------
        ValueError
            The solution label must be unique
        """

        return self.solution_dict.pop(label)
    from typing import Optional

    from pyleecan.Classes.Solution import Solution


    def replace_solution(self, solution: Solution, label: Optional[str] = ""):
        """Replace the solution in the solution_didct

        Parameters
        ----------
        solution : Solution
            solution to insert
        label : Optional[str], optional
            label of the solution corresponding , by default ""
        """
        if not label:
            label = solution.label

        self[label] = solution
    from collections.abc import ValuesView


    def values(self) -> ValuesView:
        """Return the solutions of the solution_dict

        Returns
        -------
        _type_
            _description_
        """
        return self.solution_dict.values()
    # -*- coding: utf-8 -*-


    def get_area(meshsolution, group_names=None, indices=None):
        """Get the surface area of the specified groups of a MeshSolution

        Parameters
        ----------
        meshsolution : MeshSolution
            a MeshSolution object
        group_names : list of str
            list of the groups names or string of a single group
        indices : list
            list of indices, if not given all indices are considered
        Return
        ------
        area : float
            surface area of the specified groups and indices

        """
        if group_names is not None:
            meshsol = meshsolution.get_group(group_names=group_names)
        else:
            meshsol = meshsolution

        msh = meshsol.mesh

        return msh.get_element_area(indices=indices).sum()
    # -*- coding: utf-8 -*-


    def get_indices_limited(
        meshsolution,
        label=None,
        group_names=None,
        max_value=float("Inf"),
        min_value=float("-Inf"),
    ):
        """Get the indices of the specified groups of a MeshSolution,
        with the field 'label' values magnitude must be within the given limits.

        Parameters
        ----------
        meshsolution : MeshSolution
            a MeshSolution object
        label : str
            label of a MeshSolution solution field
        group_names : list of str
            list of the groups names or string of a single group

        max_value : float
            max. field magnitude (over time)
        min_value : float
            min. field magnitude (over time)

        Return
        ------
        area : float
            surface area of the specified groups and indices

        """
        grp = meshsolution.get_group(group_names=group_names)
        msh = grp.mesh

        indices = msh.element_dict["triangle"].indice

        field = grp.get_field(label=label)

        # TODO check field size and axes
        field_mag = (field[:, :, 0] ** 2 + field[:, :, 1] ** 2) ** (1 / 2)
        field_max = field_mag.max(axis=0)
        field_min = field_mag.min(axis=0)

        idx_max = field_max >= max_value
        idx_min = field_min <= min_value

        idx = idx_max + idx_min

        if any(idx):
            inds = indices[idx]
        else:
            inds = []

        return inds
