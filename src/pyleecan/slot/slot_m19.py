# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotM19.csv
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
from pyleecan.Classes_pydantic.geometry.surf_line import SurfLine
from pyleecan.Classes_pydantic.machine.lam_slot import LamSlot
from pyleecan.Classes_pydantic.slot.slot import Slot
from pyleecan.Functions_pydantic.Plot import (
    ARROW_COLOR,
    ARROW_WIDTH,
    MAIN_LINE_COLOR,
    MAIN_LINE_STYLE,
    MAIN_LINE_WIDTH,
    P_FONT_SIZE,
    SC_FONT_SIZE,
    TEXT_BOX,
    plot_quote,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotM19(Slot):
    """trapezoidal  Slot with trapezoidal magnet with polar top

    Attributes
    ----------
    W0 : float
        Slot/magnet width. (top)
        Unit: m; Default: 0; Minimum: 0
    W1 : float
        Slot/magnet width. (bottom)
        Unit: m; Default: 0; Minimum: 0
    H0 : float
        Magnet Height
        Unit: m; Default: 0; Minimum: 0
    """

    IS_SYMMETRICAL: ClassVar = 1

    W0: float = Field(default=0, ge=0, json_schema_extra={"unit": "m"})
    """Slot/magnet width. (top)"""
    W1: float = Field(default=0, ge=0, json_schema_extra={"unit": "m"})
    """Slot/magnet width. (bottom)"""
    H0: float = Field(default=0, ge=0, json_schema_extra={"unit": "m"})
    """Magnet Height"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotM19._comp_point_coordinate
    def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo(lam=lam)

        # alpha is the angle to rotate Z0 so ||Z1,Z4|| = W1
        alpha = float(np.arcsin(self.W1 / (2 * Rbo)))

        Z1 = Rbo * np.exp(-1j * alpha)

        if self.is_outwards(lam=lam):
            Zmid = Rbo + self.H0

        else:  # inward slot
            Zmid = Rbo - self.H0

        Z2 = Zmid - 1j * (self.W0 / 2)

        point_dict = {}
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Zmid"] = Zmid
        # symetry
        point_dict["Z3"] = Z2.conjugate()
        point_dict["Z4"] = Z1.conjugate()

        return point_dict

    # Inlined from Methods.Slot.SlotM19.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of 3 Segments

        """
        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        # Creation of curve
        curve_list = []
        if self.H0 > 0:
            curve_list.append(Segment(begin=Z1, end=Z2))
        curve_list.append(Segment(begin=Z2, end=Z3))
        if self.H0 > 0:
            curve_list.append(Segment(begin=Z3, end=Z4))

        return curve_list

    # Inlined from Methods.Slot.SlotM19.check
    def check(self, lam: Lamination | Notch | None = None):
        """
        Check that the SlotM19 object is correct

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------

        """
        pass

    # Inlined from Methods.Slot.SlotM19.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        Rbo = self.get_Rbo(lam=lam)

        return float(2 * np.arcsin(self.W1 / (2 * Rbo)))

    # Inlined from Methods.Slot.SlotM19.comp_height
    def comp_height(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        point_dict = self._comp_point_coordinate(lam=lam)
        Zmid = point_dict["Zmid"]
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        Rbo = self.get_Rbo(lam=lam)

        if self.is_outwards(lam=lam):
            return np.abs(np.sqrt(Z2.real**2 + Z2.imag**2)) - np.abs(Rbo)

        else:
            return self.H0

    # Inlined from Methods.Slot.SlotM19.comp_height_active
    def comp_height_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """
        return self.comp_height(lam=lam)

    # Inlined from Methods.Slot.SlotM19.comp_surface
    def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        Rbo = self.get_Rbo(lam=lam)
        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        # The bottom is an arc
        alpha = self.comp_angle_opening(lam=lam)
        Sarc = (Rbo**2.0) / 2.0 * (alpha - np.sin(alpha))

        S1 = abs(Z1.real - Z2.real) * (self.W1 + self.W0) / 2

        if self.is_outwards(lam=lam):
            return S1 - Sarc
        else:
            return S1 + Sarc

    # Inlined from Methods.Slot.SlotM19.comp_surface_active
    def comp_surface_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot active inner surface (by analytical computation)

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Swind: float
            Slot active inner surface [m**2]

        """
        return self.comp_surface(lam=lam)  # Magnet perfectly match the slot

    # Inlined from Methods.Slot.SlotM19.get_surface_active
    def get_surface_active(
        self,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ) -> Surface:
        """Return the full active surface

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        alpha : float
            float number for rotation (Default value = 0) [rad]
        delta : complex
            complex number for translation (Default value = 0)
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        surf_act: Surface
            Surface corresponding to the Active Area
        """
        Rbo = self.get_Rbo(lam=lam)
        # get the name of the lamination
        st = self.get_name_lam(lam=lam, lam_label=lam_label)

        point_dict = self._comp_point_coordinate(lam=lam)
        Zmid = point_dict["Zmid"]
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        curve_list: list[Line] = []
        curve_list.append(Segment(begin=Z1, end=Z2))
        curve_list.append(Segment(begin=Z2, end=Z3))
        curve_list.append(Segment(begin=Z3, end=Z4))

        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(begin=Z4, end=Z1, radius=-Rbo, is_trigo_direction=False)
            )
        else:
            curve_list.append(
                Arc1(begin=Z4, end=Z1, radius=-Rbo, is_trigo_direction=False)
            )

        surface = SurfLine(
            line_list=curve_list,
            label="Wind_" + st + "_R0_T0_S0",
            point_ref=(Z1 + Z3) / 2,
        )

        # Apply transformation
        if alpha != 0:
            surface.rotate(alpha)
        if delta != 0:
            surface.translate(delta)

        return surface

    # Inlined from Methods.Slot.SlotM19.plot_schematics
    def plot_schematics(
        self,
        is_default: bool = False,
        is_return_default: bool = False,
        is_add_point_label: bool = False,
        is_add_schematics: bool = True,
        is_add_main_line: bool = True,
        type_add_active=True,
        save_path: str | None = None,
        is_show_fig: bool = True,
        fig: Figure | None = None,
        ax: Axes | None = None,
        lam: Lamination | None = None,
    ) -> tuple[Figure, Axes] | Lamination:
        """Plot the schematics of the slot

        Parameters
        ----------
        self : SlotM19
            A SlotM19 object
        is_default : bool
            True: plot default schematics, else use current slot values
        is_return_default : bool
            True: return the default lamination used for the schematics (skip plot)
        is_add_point_label : bool
            True to display the name of the points (Z1, Z2....)
        is_add_schematics : bool
            True to display the schematics information (W0, H0...)
        is_add_main_line : bool
            True to display "main lines" (slot opening and 0x axis)
        type_add_active : int
            0: No active surface, 1: active surface as winding, 2: active surface as magnet
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            To call show at the end of the method
        fig : Matplotlib.figure.Figure
            existing figure to use if None create a new one
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the data
        lam : Lamination
            Lamination of the slot (default: the parent of the slot)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the schematics
        ax : Matplotlib.axes.Axes object
            Axis containing the schematics
        -------
        lam : LamSlot
            Default lamination used for the schematics
        """
        lam = container_or_parent(self, lam, "lam")

        # Use some default parameter
        if is_default:
            # definir paramètre par défault
            slot = type(self)(Zs=4, W0=30e-3, H0=17.5e-3, W1=20e-3)
            if is_default == 1:  # Internal Rotor schematics
                lam = LamSlot(
                    Rint=0.1, Rext=0.135, is_internal=True, is_stator=False, slot=slot
                )
                if is_return_default:
                    return lam

            else:  # External Stator schematics
                lam = LamSlot(
                    Rint=0.1, Rext=0.135, is_internal=False, is_stator=True, slot=slot
                )
                if is_return_default:
                    return lam

            return slot.plot_schematics(
                is_default=False,
                is_return_default=False,
                is_add_point_label=is_add_point_label,
                is_add_schematics=is_add_schematics,
                is_add_main_line=is_add_main_line,
                type_add_active=type_add_active,
                save_path=save_path,
                is_show_fig=is_show_fig,
                fig=fig,
                ax=ax,
                lam=lam,
            )
        else:
            # Getting the main plot
            if lam is None:
                raise ParentMissingError("Error: The slot is not inside a Lamination")
            fig, ax = lam.plot(
                alpha=np.pi / self.Zs, is_show_fig=False, fig=fig, ax=ax
            )  # center slot on Ox axis
            point_dict = self._comp_point_coordinate(lam=lam)
            if self.is_outwards(lam=lam):
                sign = +1
            else:
                sign = -1

            # Adding point label
            if is_add_point_label:
                for name, Z in point_dict.items():
                    ax.text(
                        Z.real,
                        Z.imag,
                        name,
                        fontsize=P_FONT_SIZE,
                        bbox=TEXT_BOX,
                    )

            # Adding schematics
            if is_add_schematics:
                # W0
                line = Segment(begin=point_dict["Z3"], end=point_dict["Z2"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W0",
                    offset_label=sign * self.H0 * 0.4,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # W1
                plot_quote(
                    Z1=point_dict["Z1"],
                    Zlim1=point_dict["Z1"] - sign * 0.5 * self.H0,
                    Zlim2=point_dict["Z4"] - sign * 0.5 * self.H0,
                    Z2=point_dict["Z4"],
                    offset_label=0.25 * self.H0,
                    fig=fig,
                    ax=ax,
                    label="W1",
                )
                if lam.is_internal == False and lam.is_stator == True:
                    # Hkey
                    mid = point_dict["Zmid"]
                    line = Segment(begin=mid, end=mid - sign * self.H0)
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color=ARROW_COLOR,
                        linewidth=ARROW_WIDTH,
                        label="H0",
                        offset_label=1j * 0.1 * self.H0 - 0.0025,
                        is_arrow=True,
                        fontsize=SC_FONT_SIZE,
                    )

                # H0
                mid = point_dict["Zmid"]
                line = Segment(begin=mid, end=mid - sign * self.H0)
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H0",
                    offset_label=1j * 0.1 * self.H0 - 0.0025,
                    is_arrow=True,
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
                # Magnet Arc
                line = Arc1(
                    begin=point_dict["Z1"],
                    end=point_dict["Z4"],
                    radius=abs(point_dict["Z1"]),
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

            if type_add_active == 1:
                self.plot_active(
                    fig=fig,
                    ax=ax,
                    is_show_fig=False,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )
            elif type_add_active == 2:
                self.plot_active(
                    fig=fig,
                    ax=ax,
                    is_show_fig=False,
                    enforced_default_color=self.MAGNET_COLOR,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )

            # Zooming and cleaning
            W = self.W0 / 2 * 1.4
            Rint, Rext = self.comp_radius(lam=lam)

            ax.axis("equal")
            ax.set_xlim(Rint, Rext)
            ax.set_ylim(-W, W)
            manager = plt.get_current_fig_manager()
            if manager is not None:
                manager.set_window_title(type(self).__name__ + " Schematics")
            ax.set_title("")
            ax.get_legend().remove()
            ax.set_axis_off()
            fig.tight_layout()

            # Save / Show
            if save_path is not None:
                fig.savefig(save_path)
                plt.close(fig=fig)

            if is_show_fig:
                fig.show()
            return fig, ax
