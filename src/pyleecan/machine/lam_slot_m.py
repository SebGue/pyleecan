# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/LamSlotM.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic._pyleecan_model import NDArray
from pyleecan.Classes_pydantic.machine.lam_slot import LamSlot
from pyleecan.Classes_pydantic.machine.machine import Machine
from pyleecan.Functions_pydantic.utils.init_fig import init_fig
from pyleecan.Functions_pydantic.utils.labels import MAG_LAB, decode_label

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.machine.machine import Machine


class LamSlotM(LamSlot):
    """Lamination with Slot for Magnets

    Attributes
    ----------
    mur_lin_matrix : ndarray or None
        Matrix to enforce a different relative magnetic permeability for each magnet layer (shape: [Nrad, Ntan, Zs])
        Default: None
    Brm20_matrix : ndarray or None
        Matrix to enforce a different magnet remanence induction at 20degC for each magnet layer (shape: [Nrad, Ntan, Zs])
        Default: None
    """

    mur_lin_matrix: NDArray | None = None
    """Matrix to enforce a different relative magnetic permeability for each magnet layer (shape: [Nrad, Ntan, Zs])"""
    Brm20_matrix: NDArray | None = None
    """Matrix to enforce a different magnet remanence induction at 20degC for each magnet layer (shape: [Nrad, Ntan, Zs])"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.LamSlotM.comp_angle_d_axis
    def comp_angle_d_axis(self, machine: Machine | None = None) -> float:
        """Compute the angle between the X axis and the first d+ axis
        By convention a "Tooth" is centered on the X axis
        By convention the first magnet is +

        Parameters
        ----------
        self : LamSlotM
            A LamSlotM object
        machine : Machine, optional
            Machine holding the lamination (default: the parent)

        Returns
        -------
        d_angle : float
            angle between the X axis and the first d+ axis
        """

        angle = np.pi / self.get_pole_pair_number() / 2

        if self.has_magnet():
            if hasattr(self, "magnet") and self.magnet.type_magnetization == 3:
                angle = 0
            elif (
                hasattr(self, "magnet_north")
                and hasattr(self, "magnet_south")
                and self.magnet_north.type_magnetization == 3
                and self.magnet_south.type_magnetization == 3
            ):
                angle = 0

        return angle

    # Inlined from Methods.Machine.LamSlotM.get_dim_active
    def get_dim_active(self):
        """Return the dimension of the active part of the lamination (Nrad, Ntan)

        Parameters
        ----------
        self : LamSlotM
            A LamSlotM object

        Returns
        -------
        (Nrad, Ntan): tuple
            Number of layer in radial and tangential direction
        """

        if self.mur_lin_matrix is None and self.Brm20_matrix is None:
            return (1, 1)  # Default case

        # Get number of layer from enforced property matrix
        if self.mur_lin_matrix is None and self.Brm20_matrix is not None:
            mat = self.Brm20_matrix
            mat_name = "Brm20_matrix"
        elif self.mur_lin_matrix is not None and self.Brm20_matrix is None:
            mat = self.mur_lin_matrix
            mat_name = "mur_lin_matrix"
        else:
            if self.mur_lin_matrix.shape != self.Brm20_matrix.shape:
                raise Exception(
                    "Error mur_lin_matrix and Brm20_matrix shape must match"
                )
            mat = self.mur_lin_matrix
            mat_name = "Brm20_matrix and mur_lin_matrix"
        # Check matrix shape
        if len(mat.shape) != 3 or mat.shape[2] != self.slot.Zs:
            raise Exception("Error " + mat_name + " shape must be [Nrad, Ntan, Zs]!")

        return mat.shape[0:2]

    # Inlined from Methods.Machine.LamSlotM.get_magnet_number
    def get_magnet_number(self, sym: int = 1) -> int:
        """Return the number of magnet on the Lamination

        Parameters
        ----------
        self : LamSlotM
            A LamSlotM object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        N_mag : int
            Number of magnets on the lamination
        """

        p = self.get_pole_pair_number()
        return int(2 * p / sym)

    # Inlined from Methods.Machine.LamSlotM.plot
    def plot(
        self,
        fig: Figure | None = None,
        ax: Axes | None = None,
        is_lam_only: bool = False,
        sym: int = 1,
        alpha: float = 0,
        delta: complex = 0,
        is_edge_only: bool = False,
        edgecolor: str | None = None,
        is_add_arrow: bool = False,
        is_show_fig: bool = True,
        win_title: str | None = None,
        is_legend: bool = True,
        is_clean_plot: bool = False,
        is_winding_connection: bool = False,
        machine: Machine | None = None,
    ) -> tuple[Figure, Axes]:
        """Plot a Lamination with Magnets in a matplotlib fig

        Parameters
        ----------
        self : LamSlotM
            A LamSlotM object
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        is_lam_only : bool
            True to plot only the lamination (remove the magnet)
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_edge_only: bool
            To plot transparent Patches
        edgecolor:
            Color of the edges if is_edge_only=True
        is_show_fig : bool
            To call show at the end of the method
        win_title : str
            Window title
        is_legend : bool
            True to add the legend
        is_clean_plot : bool
            True to remove title, legend, axis (only machine on plot with white background)
        is_winding_connection : bool
            True to display winding connections (not used)
        machine : Machine, optional
            Machine holding the lamination (default: the parent)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """
        machine = container_or_parent(self, machine, "machine")

        if self.is_stator:
            lam_name = "Stator"
        else:
            lam_name = "Rotor"

        (fig, ax, patch_leg, label_leg) = init_fig(fig=fig, ax=ax, shape="rectangle")

        # Get the lamination surfaces
        surf_list = self.build_geometry(
            sym=sym, alpha=alpha, delta=delta, machine=machine
        )
        patches = []
        for surf in surf_list:
            label_dict = decode_label(surf.label)
            color, legend = Machine.get_color_legend_from_surface(surf, is_lam_only)

            if color is not None:
                patches.extend(
                    surf.get_patches(
                        color=color,
                        is_edge_only=is_edge_only,
                        edgecolor=edgecolor,
                    )
                )
            if not is_edge_only and legend is not None and legend not in label_leg:
                label_leg.append(legend)
                patch_leg.append(Patch(color=color))

            # Add the magnetization direction as arrow on top of the lamination
            if (
                not is_lam_only
                and MAG_LAB in label_dict["surf_type"]
                and label_dict["S_id"] == 0
            ):
                if hasattr(self, "magnet"):
                    mag_type = self.magnet.type_magnetization
                else:
                    mag_type = self.magnet_north.type_magnetization
                if is_add_arrow and mag_type in [0, 1]:  # Radial or Parallel only
                    # Create arrow coordinates
                    Zs = self.slot.Zs
                    H = self.slot.comp_height_active(lam=self)
                    for ii in range(Zs // sym):
                        # if mag is not None and mag.type_magnetization == 3:
                        #     off -= pi / 2
                        Z1 = (abs(surf.point_ref) + delta - H / 4) * np.exp(
                            1j * (ii * 2 * np.pi / Zs + np.pi / Zs + alpha)
                        )
                        Z2 = (abs(surf.point_ref) + delta + H / 4) * np.exp(
                            1j * (ii * 2 * np.pi / Zs + np.pi / Zs + alpha)
                        )
                        # Change arrow direction for North/South
                        if ii % 2 == 1:
                            ax.annotate(
                                text="",
                                xy=(Z1.real, Z1.imag),
                                xytext=(Z2.real, Z2.imag),
                                arrowprops=dict(
                                    arrowstyle="->", linewidth=1, color="b"
                                ),
                            )
                        else:
                            ax.annotate(
                                text="",
                                xy=(Z2.real, Z2.imag),
                                xytext=(Z1.real, Z1.imag),
                                arrowprops=dict(
                                    arrowstyle="->", linewidth=1, color="b"
                                ),
                            )

        ax.set_xlabel("(m)")
        ax.set_ylabel("(m)")
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")

        # The Lamination is centered in the figure
        Lim = self.Rext * 1.5
        ax.set_xlim(-Lim, Lim)
        ax.set_ylim(-Lim, Lim)

        # Window title
        if win_title is None and machine is not None and machine.name not in [None, ""]:
            win_title = machine.name + " " + lam_name
        elif win_title is None:
            win_title = lam_name
        manager = plt.get_current_fig_manager()
        if manager is not None:
            manager.set_window_title(win_title)

        # Add the legend
        if not is_edge_only:
            ax.set_title(f"{lam_name} with Magnet")

            if is_legend:
                ax.legend(patch_leg, label_leg)

        # Clean figure
        if is_clean_plot:
            ax.set_axis_off()
            ax.axis("equal")
            if ax.get_legend() is not None:
                ax.get_legend().remove()
            ax.set_title("")

        if is_show_fig:
            fig.show()
        return fig, ax
