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
    from numpy import real

    from ....definitions import config_dict

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]


    def plot_mesh_field(
        pv_plotter,
        sargs,
        field_name,
        clim=None,
        mesh_pv=None,
        field=None,
        phase=1,
        colormap=COLOR_MAP,
    ):
        mesh_pv[field_name] = real(field * phase)
        mesh_field = mesh_pv

        pv_plotter.add_mesh(
            mesh_field,
            scalars=field_name,
            show_edges=False,
            cmap=colormap,
            clim=clim,
            scalar_bar_args=sargs,
        )
    # -*- coding: utf-8 -*-

    from numpy import abs as np_abs
    from numpy import max as np_max
    from numpy import min as np_min
    from numpy import real

    from ....definitions import config_dict

    COLOR_MAP = config_dict["PLOT"]["COLOR_DICT"]["COLOR_MAP"]


    def plot_surf_deflection(
        pv_plotter,
        sargs,
        surf_pv,
        vect_field,
        field,
        field_name,
        clim=None,
        factor=None,
        phase=1,
    ):
        """Plot a vector field as arrow (or glyph) using pyvista plotter.

        Parameters
        ----------
        pv_plotter : pyvista.Plotter
            a pyvista plotting object
        *sargs: list of strings
            List of arguments for the scalar bar
        surf_pv : UnstructuredGrid
            a pyvista surface mesh object
        vect_field : ndaray
            field to plot
        field : ndarray
            a vector field to plot as glyph
        field_name : str
            name of the field
        clim : list
            a list of 2 elements for the limits of the colorbar
        factor : float
            amplitude factor for vector field
        phase : complex
            coefficient to change the phase of the plot

        Returns
        -------
        """

        # Compute colorbar boundaries
        if clim is None:
            clim = [np_min(real(field)), np_max(real(field))]
            if (clim[1] - clim[0]) / clim[1] < 0.01:
                clim[0] = -abs(clim[1])
                clim[1] = abs(clim[1])

        # Compute deformation factor
        if factor is None:
            factor = 0.2 * np_max(np_abs(surf_pv.bounds)) / np_max(np_abs(vect_field))

        # Compute pyvista object
        # Add field to surf
        surf_pv.point_data[field_name] = real(vect_field * phase) * factor
        surf_pv.active_vectors_name = field_name

        # Warp by vectors
        surf_warp = surf_pv.warp_by_vector()

        # Add normal field amplitude for colormap
        surf_warp[field_name] = real(field * phase)

        # Plot mesh
        pv_plotter.add_mesh(
            surf_pv, color="grey", opacity=0.7, show_edges=True, edge_color="white"
        )

        # Plot deflection
        pv_plotter.add_mesh(
            surf_warp,
            scalars=field_name,
            opacity=1,
            show_edges=False,
            cmap=COLOR_MAP,
            clim=clim,
            scalar_bar_args=sargs,
        )
from typing import Tuple

import matplotlib as mpl
import matplotlib.pyplot as plt
from numpy import abs as np_abs
from numpy import hstack
from numpy import max as np_max
from numpy import ndarray, real, zeros
from pyvista import PolyData, UnstructuredGrid

from ....Classes.MeshSolution import MeshSolution


def get_arrows_plt(
    mesh_pv: UnstructuredGrid,
    field: ndarray,
    meshsol: MeshSolution,
    factor: float,
    is_point_arrow: bool,
    phase: complex = 1 + 0j,
) -> Tuple[PolyData, float]:
    """Create a pyvista arrow plot

    Parameters
    ----------
    mesh_pv : UnstructuredGrid
        a pyvista mesh object
    field : ndarray
        a vector field to plot as glyph
    meshsol : MeshSolution
        a MeshSolution object
    factor : float
        an amplitude factor for the glyph plot
    is_point_arrow : bool
        True to plot arrows on the nodes
    phase : complex
        a phase shift to apply on the plot

    Returns
    -------
    arrows_plt : PolyData
        a pyvista object to plot glyph
    factor : float
        an amplitude factor for the plot glyph
    """

    vect_field = real(field * phase)

    # Compute default factor if needed
    if factor is None:
        factor = 0.2 * np_max(np_abs(mesh_pv.bounds)) / np_max(np_abs(vect_field))

    # Add third dimension if needed
    solution = meshsol.get_solution()
    if solution.dimension == 2:
        vect_field = hstack((vect_field, zeros((vect_field.shape[0], 1))))

    # Add field to mesh
    if is_point_arrow:
        mesh_pv.vectors = vect_field * factor
        arrows_plt = mesh_pv.arrows
    else:
        mesh_pv["field"] = vect_field
        mesh_cell = mesh_pv.point_data_to_cell_data()
        surf = mesh_cell.extract_geometry()
        centers2 = surf.cell_centers()
        centers2.vectors = surf["field"] * factor
        arrows_plt = centers2.arrows

    return arrows_plt, factor
