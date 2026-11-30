# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/BoreFlower.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import ParentMissingError
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.geometry.arc1 import Arc1
from pyleecan.Classes_pydantic.geometry.segment import Segment
from pyleecan.Classes_pydantic.machine.bore import Bore
from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.definitions import config_dict
from pyleecan.Functions_pydantic.Plot import (
    ARROW_COLOR,
    ARROW_WIDTH,
    MAIN_LINE_COLOR,
    MAIN_LINE_STYLE,
    MAIN_LINE_WIDTH,
    SC_FONT_SIZE,
)
from pyleecan.Functions_pydantic.utils.geometry import comp_flower_arc

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.machine.lamination import Lamination


class BoreFlower(Bore):
    """Class for Bore flower shape

    Attributes
    ----------
    N : int
        Number of flower arc
        Default: 8; Minimum: 0
    Rarc : float
        Radius of the flower arc
        Unit: m; Default: 0.01; Minimum: 0
    """

    MAGNET_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]

    N: int = Field(default=8, ge=0)
    """Number of flower arc"""
    Rarc: float = Field(default=0.01, ge=0, json_schema_extra={"unit": "m"})
    """Radius of the flower arc"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.BoreFlower.comp_periodicity_spatial
    def comp_periodicity_spatial(self) -> tuple[int | None, bool]:
        """Compute the periodicity factor of the Bore

        Parameters
        ----------
        self : BoreFlower
            A BoreFlower object

        Returns
        -------
        per_a : int
            Number of spatial periodicities of the bore
        is_antiper_a : bool
            True if an spatial anti-periodicity is possible after the periodicities
        """

        return self.N, False

    # Inlined from Methods.Machine.BoreFlower.get_bore_line
    def get_bore_line(
        self, prop_dict: dict | None = None, lam: Lamination | None = None
    ) -> list:
        """Return the bore line description

        Parameters
        ----------
        self : BoreFlower
            A BoreFlower object
        prop_dict : dict
            Property dictionary to apply on the lines
        lam : Lamination, optional
            Lamination holding the bore (default: the parent)

        Returns
        -------
        bore_list : list
            List of bore lines
        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            if self.is_yoke(lam=lam):
                R = lam.get_Ryoke()
            else:
                R = lam.get_Rbo()
        else:
            raise ParentMissingError(
                "Error: The Bore object is not inside a Lamination"
            )

        # Compute the shape
        (alpha_lim, zL, zR) = comp_flower_arc(2 * np.pi / self.N, self.Rarc, R)

        # Create the lines
        bore_list = []
        for ii in range(self.N):
            rot = np.exp(1j * (2 * np.pi / self.N * (ii - 1) + self.alpha))
            arc = Arc1(
                begin=zR * rot, end=zL * rot, radius=self.Rarc, prop_dict=prop_dict
            )
            bore_list.append(arc)
        return bore_list

    # Inlined from Methods.Machine.BoreFlower.plot_schematics
    def plot_schematics(
        self,
        is_default: bool = False,
        is_add_schematics: bool = True,
        is_add_main_line: bool = True,
        save_path: str | None = None,
        is_show_fig: bool = True,
        fig: Figure | None = None,
        ax: Axes | None = None,
        lam: Lamination | None = None,
    ) -> tuple[Figure, Axes]:
        """Plot the schematics of the slot

        Parameters
        ----------
        self : BoreFlower
            A BoreFlower object
        is_default : bool
            True: plot default schematics, else use current slot values
        is_add_schematics : bool
            True to display the schematics information (W0, H0...)
        is_add_main_line : bool
            True to display "main lines" (slot opening and 0x axis)
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        lam : Lamination, optional
            Lamination holding the bore (default: the parent)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the schematics
        ax : Matplotlib.axes.Axes object
            Axis containing the schematics
        """
        lam = container_or_parent(self, lam, "lam")

        # Use some default parameter
        if is_default:
            bore = type(self)(N=8, Rarc=0.2, alpha=np.pi / 8)
            lam = Lamination(
                Rint=0.135, Rext=0.3, is_internal=True, is_stator=False, bore=bore
            )
            return bore.plot_schematics(
                is_default=False,
                is_add_schematics=is_add_schematics,
                is_add_main_line=is_add_main_line,
                save_path=save_path,
                is_show_fig=is_show_fig,
                fig=fig,
                ax=ax,
                lam=lam,
            )
        else:
            # Getting the main plot
            if lam is None:
                raise ParentMissingError("Error: The bore is not inside a Lamination")
            fig, ax = lam.plot(is_show_fig=False, fig=fig, ax=ax)

            # Comp point coordinates
            lines = self.get_bore_line(lam=lam)
            Zc = lines[1].get_center()
            Z1 = lines[1].get_begin()
            Z2 = lines[1].get_end()
            Zm0 = lines[1].get_middle()
            Zm1 = lines[2].get_middle()
            Rbo = lam.get_Rbo()
            H = self.Rarc / 8  # Small distance for label placement

            # Adding schematics
            if is_add_schematics:
                # Rarc
                line = Segment(begin=Zc, end=Zm0)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="Rarc",
                    offset_label=1j * H * 1.5,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # Alpha0
                line = Arc1(
                    begin=Rbo,
                    end=Zm0,
                    radius=Rbo,
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="alpha",
                    offset_label=H,
                    fontsize=SC_FONT_SIZE,
                )

            if is_add_main_line:
                # Ox axis
                line = Segment(begin=0, end=lam.Rext * 1.5)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Rarc
                line = Segment(begin=Zc, end=Z1)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=Zc, end=Z2)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Machine center
                line = Segment(begin=0, end=Rbo * np.exp(1j * np.angle(Z2)))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Rbo circle arc
                line = Arc1(
                    begin=Rbo * np.exp(-1j * np.pi / 2),
                    end=Rbo * np.exp(1j * np.pi / 2),
                    radius=Rbo,
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Arc1(
                    begin=Rbo * np.exp(1j * np.pi / 2),
                    end=Rbo * np.exp(-1j * np.pi / 2),
                    radius=Rbo,
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

            # Zooming and cleaning

            ax.axis("equal")
            ax.set_xlim(0, Rbo)
            ax.set_ylim(-Rbo / 10, Rbo * 1.1)
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(type(self).__name__ + " Schematics")
            ax.set_title("")
            ax.get_legend().remove()
            ax.set_axis_off()

            # Save / Show
            if save_path is not None:
                fig.savefig(save_path)
                plt.close(fig=fig)

            if is_show_fig:
                fig.show()
            return fig, ax
