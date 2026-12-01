from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle as Circle_patches
from matplotlib.patches import Patch
from pydantic import Field

from pyleecan._core.check import needed
from pyleecan._core.errors import C12_WireDontFit, NotPlotableError
from pyleecan.definitions import config_dict
from pyleecan.geometry.segment import Segment
from pyleecan.machine.conductor import Conductor
from pyleecan.scidatatool.plot.figure import init_fig
from pyleecan.machine.utils.schematics import (
    ARROW_COLOR,
    ARROW_WIDTH,
    SC_FONT_SIZE,
    TEXT_BOX,
)
from pyleecan.scidatatool.plot.figure import remove_legend

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.machine.lamination import Lamination
    from pyleecan.machine.winding import Winding


class CondType12(Conductor):
    """parallel stranded conductor consisting of at least a single round wire

    Attributes
    ----------
    Wwire : float
        cf schematics, single strand diameter without insulation
        Unit: m; Default: 0.015; Minimum: 0
    Wins_cond : float or None
        (advanced) cf schematics, conductor diameter
        Unit: m; Default: 0.015; Minimum: 0
    Nwppc : int
        number of strands in parallel per conductor
        Default: 1; Minimum: 1
    Wins_wire : float or None
        (advanced) cf schematics, winding strand insulation thickness
        Unit: m; Default: 0; Minimum: 0
    Kwoh : float or None
        winding overhang factor which describes the fact that random round wire end-windings can be more or less compressed (0.5 for small motors, 0.8 for large motors) - can be used to tune the average turn length (relevant if type_cond==1)
        Default: 0.5; Minimum: 0
    """

    COND_INS_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"][
        2
    ].copy()

    Wwire: float = Field(default=0.015, ge=0, json_schema_extra={"unit": "m"})
    """cf schematics, single strand diameter without insulation"""
    Wins_cond: float | None = Field(
        default=0.015, ge=0, json_schema_extra={"unit": "m"}
    )
    """(advanced) cf schematics, conductor diameter"""
    Nwppc: int = Field(default=1, ge=1)
    """number of strands in parallel per conductor"""
    Wins_wire: float | None = Field(default=0, ge=0, json_schema_extra={"unit": "m"})
    """(advanced) cf schematics, winding strand insulation thickness"""
    Kwoh: float | None = Field(default=0.5, ge=0)
    """winding overhang factor which describes the fact that random round wire end-windings can be more or less compressed (0.5 for small motors, 0.8 for large motors) - can be used to tune the average turn length (relevant if type_cond==1)"""

    def _Wins_wire(self) -> float:
        """Thickness of the strand insulation (None: no insulation)"""
        return 0 if self.Wins_wire is None else self.Wins_wire

    def _Wins_cond(self) -> float:
        """Conductor diameter"""
        return needed(self.Wins_cond, "Wins_cond")

    # Inlined from Methods.Machine.CondType12.check
    def check(self) -> None:
        """Check that the Conductor object is correct

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        None

        Raises
        _______
        C12_WireDontFit
            The wire is too big to fit in the conductor
        C12_WireDontFit
            The wires are too big to fit in the conductor
        """

        if self.Wins_cond is None and self.Nwppc > 1:
            return  # Conductor diameter unknown

        Swire = (
            np.power((self.Wwire + 2 * self._Wins_wire()) / 2.0, 2) * np.pi * self.Nwppc
        )
        Scond = self.comp_surface()

        if Swire > Scond * (1 + 1e-9):  # Same diameters: rounding errors
            if self.Nwppc == 1:
                raise C12_WireDontFit("The wire is too big to fit in the conductor")
            else:
                raise C12_WireDontFit("The wires are too big to fit in the conductor")

    # Inlined from Methods.Machine.CondType12.comp_height
    def comp_height(self) -> float:
        """Compute the height of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        H: float
            Height of the conductor [m]

        """

        return self.comp_width()

    # Inlined from Methods.Machine.CondType12.comp_height_wire
    def comp_height_wire(
        self, winding: Winding | None = None, lam: Lamination | None = None
    ) -> float:
        """Return wire diameter

        Parameters
        ----------
        self : CondType12
            A CondType12 object
        winding : Winding, optional
            Winding holding the object
        lam : Lamination, optional
            Lamination of the winding

        Returns
        -------
        W: float
            Wire diameter [m]

        """

        return self.Wwire

    # Inlined from Methods.Machine.CondType12.comp_nb_circumferential_wire
    def comp_nb_circumferential_wire(self) -> int:
        """Return number of adjacent wires in circumferential direction

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Nwppc_tan: int
            Number of adjacent wires in circumferential direction

        """

        return int(np.sqrt(self.Nwppc))

    # Inlined from Methods.Machine.CondType12.comp_nb_radial_wire
    def comp_nb_radial_wire(self) -> int:
        """Return number of adjacent wires in radial direction

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Nwppc_rad: int
            Number of adjacent wires in radial direction

        """

        return int(np.sqrt(self.Nwppc))

    # Inlined from Methods.Machine.CondType12.comp_surface
    def comp_surface(self) -> float:
        """Compute the surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        S: float
            Surface of the conductor (with insulation) [m**2]

        """

        return np.pi * ((self.comp_width() / 2.0) ** 2)

    # Inlined from Methods.Machine.CondType12.comp_surface_active
    def comp_surface_active(self) -> float:
        """Compute the active surface of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        Sact: float
            Surface without insulation [m**2]

        """

        Sact = ((self.Wwire / 2.0) ** 2) * np.pi * self.Nwppc

        return Sact

    # Inlined from Methods.Machine.CondType12.comp_width
    def comp_width(self) -> float:
        """Compute the width of the conductor

        Parameters
        ----------
        self : CondType12
            A CondType12 object

        Returns
        -------
        W: float
            Width of the conductor [m]

        """

        if self.Wins_cond is None:
            if self.Nwppc == 1:
                Wins_wire = self._Wins_wire() if self._Wins_wire() is not None else 0
                width = self.Wwire + 2 * Wins_wire
            else:
                raise Exception("Conductor diameter not set")
        else:
            width = self.Wins_cond

        return width

    # Inlined from Methods.Machine.CondType12.comp_width_wire
    def comp_width_wire(
        self, winding: Winding | None = None, lam: Lamination | None = None
    ) -> float:
        """Return wire diameter

        Parameters
        ----------
        self : CondType12
            A CondType12 object
        winding : Winding, optional
            Winding holding the object
        lam : Lamination, optional
            Lamination of the winding

        Returns
        -------
        W: float
            Wire diameter [m]

        """

        return self.Wwire

    # Inlined from Methods.Machine.CondType12.is_round_wire
    def is_round_wire(self) -> bool:
        """Return if wire is round

        Parameters
        ----------
        self : CondType11
            A CondType11 object

        Returns
        -------
        is_round_wire: bool
            is_round_wire is always False since wire is rectangular

        """

        return True

    # Inlined from Methods.Machine.CondType12.plot
    def plot(
        self,
        is_show_fig: bool = True,
        fig: Figure | None = None,
        ax: Axes | None = None,
    ) -> tuple[Figure, Axes]:
        """Plot a Conductor in a matplotlib fig

        Parameters
        ----------
        self : CondType12
            A CondType12 object
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot

        Raises
        _______
        NotPlotableError
            You can't plot a coil with Nwppc>4
        """

        patches_list = []

        # Conductor insultation
        patches_list.append(
            Circle_patches((0, 0), self._Wins_cond() / 2, color=self.COND_INS_COLOR)
        )

        # Computation of the center of the wire
        center_list = []
        if self.Nwppc == 1:
            center_list.append((0, 0))
        elif self.Nwppc == 2:
            center_list.append((0, self.Wwire / 2 + self._Wins_wire()))
            center_list.append((0, -self.Wwire / 2 - self._Wins_wire()))
        elif self.Nwppc == 3:
            # The 3 centers are on the edges of an Equilateral Triangle
            # (side length : a = Dwire + 2Wins_wire)
            # The Radius of the circumscribed cercle is : a *sqrt(3)/3
            R = (self.Wwire + 2 * self._Wins_wire()) * np.sqrt(3) / 3.0
            center_list.append((0, R))
            # We found the coordinate of the other center by complex rotation
            Z2 = R * 1j * np.exp(1j * 2 * np.pi / 3)
            Z3 = R * 1j * np.exp(-1j * 2 * np.pi / 3)
            center_list.append((Z2.real, Z2.imag))
            center_list.append((Z3.real, Z3.imag))
        elif self.Nwppc == 4:
            # The 4 centers are on the edges of a square
            # (side length : a =Dwire + 2Wins_wire)
            a = self.Wwire / 2 + self._Wins_wire()
            center_list.append((a, a))
            center_list.append((a, -a))
            center_list.append((-a, a))
            center_list.append((-a, -a))
        else:
            raise NotPlotableError("You can't plot a coil with Nwppc>4")

        # Creation of the wires
        for center in center_list:
            # Wire insulation
            patches_list.append(
                Circle_patches(
                    center, self.Wwire / 2 + self._Wins_wire(), color=self.INS_COLOR
                )
            )
            # Wire conductor
            patches_list.append(
                Circle_patches(center, self.Wwire / 2, color=self.COND_COLOR)
            )

        # Display
        (fig, ax, _, _) = init_fig(fig=fig, ax=ax)
        for patch in patches_list:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")

        # The conductor is centered
        ax_lim = self._Wins_cond() / 2 + self._Wins_cond() / 10
        ax.set_xlim(-ax_lim, ax_lim)
        ax.set_ylim(-ax_lim, ax_lim)

        # Legend
        patch_leg = []  # Symbol
        label_leg = []  # Text
        patch_leg.append(Patch(color=self.COND_INS_COLOR))
        label_leg.append("Coil insulation")
        patch_leg.append(Patch(color=self.INS_COLOR))
        label_leg.append("Wire insulation")
        patch_leg.append(Patch(color=self.COND_COLOR))
        label_leg.append("Active wire section")

        ax.legend(patch_leg, label_leg)
        if is_show_fig:
            fig.show()
        return fig, ax

    # Inlined from Methods.Machine.CondType12.plot_schematics
    def plot_schematics(
        self,
        is_default: bool = False,
        is_add_schematics: bool = True,
        is_add_main_line: bool = True,
        save_path: str | None = None,
        is_show_fig: bool = True,
        fig: Figure | None = None,
        ax: Axes | None = None,
        is_single: bool = False,
    ) -> tuple[Figure, Axes]:
        """Plot the schematics of the slot

        Parameters
        ----------
        self : CondType12
            A CondType12 object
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

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        # Use some default parameter
        if is_default and is_single:
            cond = type(self)(Wins_cond=40e-3, Wwire=35e-3, Wins_wire=5e-3, Nwppc=1)
            return cond.plot_schematics(
                is_default=False,
                is_add_schematics=is_add_schematics,
                is_add_main_line=is_add_main_line,
                save_path=save_path,
                is_show_fig=is_show_fig,
                fig=fig,
                ax=ax,
                is_single=is_single,
            )
        elif is_default:
            cond = type(self)(Wins_cond=40e-3, Wwire=10e-3, Wins_wire=2e-3, Nwppc=4)
            return cond.plot_schematics(
                is_default=False,
                is_add_schematics=is_add_schematics,
                is_add_main_line=is_add_main_line,
                save_path=save_path,
                is_show_fig=is_show_fig,
                fig=fig,
                ax=ax,
            )
        else:
            # Getting the main plot
            fig, ax = self.plot(
                is_show_fig=False, fig=fig, ax=ax
            )  # center slot on Ox axis
            a = self.Wwire / 2 + self._Wins_wire()

            # Adding schematics
            if is_add_schematics:
                if is_single:
                    # Wwire
                    line = Segment(begin=-self.Wwire / 2, end=self.Wwire / 2)
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="Conductor diameter",
                        offset_label=1j * self._Wins_wire() / 2,
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )
                    # Wins_wire
                    line = Segment(
                        begin=1j * (self.Wwire / 2 + self._Wins_wire()),
                        end=1j * self.Wwire / 2,
                    )
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="Insulator thickness",
                        offset_label=self._Wins_wire() / 2,
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )
                else:
                    # Wwire
                    line = Segment(
                        begin=a - self.Wwire / 2 + 1j * a,
                        end=a + self.Wwire / 2 + 1j * a,
                    )
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="Strand diameter",
                        offset_label=1j * self._Wins_wire(),
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )
                    # Wins_wire
                    line = Segment(
                        begin=-self.Wwire / 2
                        - self._Wins_wire()
                        + 1j * self._Wins_wire(),
                        end=-self.Wwire / 2 - self._Wins_wire(),
                    )
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="Insulator thickness",
                        offset_label=-8 * self._Wins_wire(),
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )
                    # Wins_cond
                    line = Segment(
                        begin=-1j * self._Wins_cond() / 2,
                        end=1j * self._Wins_cond() / 2,
                    )
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="Overall diameter",
                        offset_label=-1j * self._Wins_cond() * 0.25
                        + self._Wins_wire() / 2,
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )
                    # Nwppc_rad
                    ax.text(
                        -a - 2 * self.Wwire,
                        2.5 * a,
                        "Strands in hand: 4",
                        fontsize=SC_FONT_SIZE,
                        bbox=TEXT_BOX,
                    )

            # Zooming and cleaning
            if is_single:
                W = self.comp_width() * 1.2
            else:
                W = self.comp_width() * 1.05

            ax.axis("equal")
            ax.set_xlim(-W / 2, W / 2)
            ax.set_ylim(-W / 2, W / 2)
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(type(self).__name__ + " Schematics")
            ax.set_title("")
            remove_legend(ax)
            ax.set_axis_off()

            # Save / Show
            if save_path is not None:
                fig.savefig(save_path)
                plt.close(fig=fig)

            if is_show_fig:
                fig.show()
            return fig, ax
