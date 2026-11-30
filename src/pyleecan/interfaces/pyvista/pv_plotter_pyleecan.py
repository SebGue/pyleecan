    from typing import Any, Dict, Optional, Tuple

    from pyvista.plotting import BasePlotter, Plotter, themes

    from ....definitions import config_dict

    FONT_FAMILY_PYVISTA = config_dict["PLOT"]["FONT_FAMILY_PYVISTA"]


    def configure_plot(
        pv_plotter: Optional[BasePlotter], win_title: str, is_show_axes: bool = True
    ) -> Tuple[BasePlotter, Dict[str, Any]]:
        """Configure a pyvista plot. If the plotter doesn't exist, create one depending on available package: PyVista or PyVistaQt.

        Parameters
        ----------
        pv_plotter : pyvista plotter
            a pyvista plotter
        win_title : str
            title of the window
        save_path : str
            path where to save the plot
        """

        if pv_plotter is None:
            # Instantiate pv_plotter
            pv_plotter = Plotter(
                notebook=False, title=win_title, theme=themes.DocumentTheme()
            )

        # isometric view with z towards left
        pv_plotter.view_isometric()

        if is_show_axes:
            pv_plotter.add_axes(
                color="k", x_color="#da3061", y_color="#0069a1", z_color="#bbcf1c"
            )
        sargs = dict(
            interactive=True,
            title_font_size=12,
            label_font_size=10,
            font_family=FONT_FAMILY_PYVISTA,
            color="black",
        )

        return pv_plotter, sargs
    # -*- coding: utf-8 -*-

    import numpy as np
    from pyvista import UnstructuredGrid

    from ....definitions import config_dict

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]


    def plot_glyph_pv(
        pv_plotter,
        mesh_pv: UnstructuredGrid,
        vect_field: np.ndarray,
        is_point_arrow,
        factor=1,
        phase=1,
    ):
        """Plot a vector field as arrow (or glyph) using pyvista plotter.

        Parameters
        ----------
        pv_plotter : pyvista.Plotter
            a pyvista plotting object
        mesh_pv : UnstructuredGrid
            a pyvista mesh object
        vect_field : ndaray
            field to plot
        is_point_arrow : bool
            True to plot arrows on the nodes
        factor : float
            amplitude factor for vector field
        phase : complex
            coefficient to change the phase of the plot

        Returns
        -------
        """

        field = np.real(vect_field * factor * phase)
        is_nodal_sol = field.shape[0] == mesh_pv.n_points

        # Add field to mesh
        if is_nodal_sol:
            mesh_pv.point_data["field_to_plot"] = field
            mesh_pv.set_active_vectors("field_to_plot", "point")
            if is_point_arrow:
                arrows_plt = mesh_pv.arrows
            else:
                # Convert point_data to cell data
                mesh_cell = mesh_pv.point_data_to_cell_data()
                surf = mesh_cell.extract_geometry()
                centers2 = surf.cell_centers()
                centers2.vectors = surf["field_to_plot"]
                arrows_plt = centers2.arrows

        else:
            mesh_pv.cell_data["field_to_plot"] = field
            mesh_pv.active_vectors_name = "field_to_plot"
            if is_point_arrow:
                mesh_node = mesh_pv.cell_data_to_point_data()
                mesh_node.set_active_vectors("field_to_plot", "cell")
                arrows_plt = mesh_node.arrows

            else:
                cell_centers = mesh_pv.cell_centers()
                cell_centers.set_active_vectors("field_to_plot", "cell")
                arrows_plt = cell_centers.arrows

        pv_plotter.add_mesh(arrows_plt, color="red")
