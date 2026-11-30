# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotM14.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import ParentMissingError, SlotCheckError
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
)
from pyleecan.Functions_pydantic.utils.geometry import comp_flower_arc

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotM14(Slot):
    """Polar Slot with Polar magnet with circular top

    Attributes
    ----------
    W0 : float
        Slot isthmus angular width.
        Unit: rad; Default: 0.0122; Minimum: 0
    H0 : float
        Slot isthmus height.
        Unit: m; Default: 0.001; Minimum: 0
    W1 : float
        Magnet angular width
        Unit: rad; Default: 0.0122; Minimum: 0
    H1 : float
        Magnet Height
        Unit: m; Default: 0.001; Minimum: 0
    Rtopm : float
        Radius of the magnet top
        Unit: m; Default: 0.001; Minimum: 0
    """

    IS_SYMMETRICAL: ClassVar = 1

    W0: float = Field(default=0.0122, ge=0, json_schema_extra={"unit": "rad"})
    """Slot isthmus angular width."""
    H0: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Slot isthmus height."""
    W1: float = Field(default=0.0122, ge=0, json_schema_extra={"unit": "rad"})
    """Magnet angular width"""
    H1: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Magnet Height"""
    Rtopm: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Radius of the magnet top"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotM14._comp_point_coordinate
    def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo(lam=lam)

        Z1 = Rbo * np.exp(-1j * self.W0 / 2)
        Z4 = Rbo * np.exp(+1j * self.W0 / 2)

        if self.is_outwards(lam=lam):
            Z2 = (Rbo + self.H0) * np.exp(-1j * self.W0 / 2)
            Z3 = (Rbo + self.H0) * np.exp(+1j * self.W0 / 2)
            ZM1 = (Rbo + self.H0) * np.exp(-1j * self.W1 / 2)
            ZM4 = (Rbo + self.H0) * np.exp(+1j * self.W1 / 2)
            (alpha_lim, ZM3, ZM2) = comp_flower_arc(
                abs(np.angle(ZM1) - np.angle(ZM4)), self.Rtopm, abs(ZM1) - self.H1
            )
            ZM0 = Rbo + self.H0 - self.H1
            Zc = ZM0 + self.Rtopm
        else:
            Z2 = (Rbo - self.H0) * np.exp(-1j * self.W0 / 2)
            Z3 = (Rbo - self.H0) * np.exp(+1j * self.W0 / 2)
            ZM1 = (Rbo - self.H0) * np.exp(-1j * self.W1 / 2)
            ZM4 = (Rbo - self.H0) * np.exp(+1j * self.W1 / 2)
            (alpha_lim, ZM3, ZM2) = comp_flower_arc(
                abs(np.angle(ZM1) - np.angle(ZM4)), self.Rtopm, abs(ZM1) + self.H1
            )
            ZM0 = Rbo - self.H0 + self.H1
            Zc = ZM0 - self.Rtopm

        point_dict = {}
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM0"] = ZM0
        point_dict["Zc"] = Zc
        # symetry
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["ZM3"] = ZM3
        point_dict["ZM4"] = ZM4

        return point_dict

    # Inlined from Methods.Slot.SlotM14.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of 3 Segments

        """
        Rbo = self.get_Rbo(lam=lam)
        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]

        # Creation of curve
        curve_list = []
        if self.H0 > 0:
            curve_list.append(Segment(begin=Z1, end=Z2))
        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(begin=Z2, end=Z3, radius=Rbo + self.H0, is_trigo_direction=True)
            )
        else:
            curve_list.append(
                Arc1(begin=Z2, end=Z3, radius=Rbo - self.H0, is_trigo_direction=True)
            )
        if self.H0 > 0:
            curve_list.append(Segment(begin=Z3, end=Z4))

        return curve_list

    # Inlined from Methods.Slot.SlotM14.check
    def check(self, lam: Lamination | Notch | None = None) -> None:
        """Check that the SlotM11 object is correct

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        None
        """
        if self.W0 < self.W1:
            raise SlotCheckError("You must have W1 <= W0")

    # Inlined from Methods.Slot.SlotM14.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return self.W0

    # Inlined from Methods.Slot.SlotM14.comp_height
    def comp_height(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H0

    # Inlined from Methods.Slot.SlotM14.comp_height_active
    def comp_height_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        return self.H1

    # Inlined from Methods.Slot.SlotM14.comp_surface
    def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        R1 = abs(Z1)
        R2 = abs(Z2)

        S1 = np.pi * R1**2 * (self.W0 / (2 * np.pi))
        S2 = np.pi * R2**2 * (self.W0 / (2 * np.pi))

        return abs(S1 - S2)

    # Inlined from Methods.Slot.SlotM14.comp_surface_active
    def comp_surface_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot inner active surface (by analytical computation)

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Swind: float
            Slot inner active surface [m**2]

        """

        point_dict = self._comp_point_coordinate(lam=lam)
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]

        R1 = abs(ZM1)
        R2 = abs(ZM2)

        S1 = np.pi * R1**2 * (self.W1 / (2 * np.pi))
        S2 = np.pi * R2**2 * (self.W1 / (2 * np.pi))

        # Arc (Zm1,0,Zm2)
        alpha = -2 * np.angle(ZM2)
        Sarc1 = (R2**2.0) / 2.0 * (alpha - np.sin(alpha))

        # Arc (ZM1, Zc, ZM2)
        alpha = 2 * float(np.arcsin(-ZM2.imag / self.Rtopm))
        Sarc2 = (self.Rtopm**2.0) / 2.0 * (alpha - np.sin(alpha))

        return abs(S1 - S2) - Sarc1 + Sarc2

    # Inlined from Methods.Slot.SlotM14.get_surface_active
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
        self : SlotM14
            A SlotM14 object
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

        # get the name of the lamination
        st = self.get_name_lam(lam=lam, lam_label=lam_label)
        Rbo = self.get_Rbo(lam=lam)

        point_dict = self._comp_point_coordinate(lam=lam)
        ZM1 = point_dict["ZM1"]
        ZM2 = point_dict["ZM2"]
        ZM3 = point_dict["ZM3"]
        ZM4 = point_dict["ZM4"]
        Z1 = point_dict["Z1"]
        Z4 = point_dict["Z4"]

        curve_list: list[Line] = []
        # Case Z2-Z1 overlapping with ZM1-ZM2
        if self.H0 != 0 and self.H0 < self.H1 and self.W0 == self.W1:
            curve_list.append(Segment(begin=ZM1, end=Z1))
            curve_list.append(Segment(begin=Z1, end=ZM2))
        else:
            curve_list.append(Segment(begin=ZM1, end=ZM2))

        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(begin=ZM2, end=ZM3, radius=self.Rtopm, is_trigo_direction=True)
            )
        else:
            curve_list.append(
                Arc1(begin=ZM2, end=ZM3, radius=self.Rtopm, is_trigo_direction=True)
            )

        # Case Z3-Z4 overlapping with ZM3-ZM4
        if self.H0 != 0 and self.H0 < self.H1 and self.W0 == self.W1:
            curve_list.append(Segment(begin=ZM3, end=Z4))
            curve_list.append(Segment(begin=Z4, end=ZM4))
        else:
            curve_list.append(Segment(begin=ZM3, end=ZM4))

        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(
                    begin=ZM4, end=ZM1, radius=-Rbo - self.H0, is_trigo_direction=False
                )
            )
        else:
            curve_list.append(
                Arc1(
                    begin=ZM4, end=ZM1, radius=-Rbo + self.H0, is_trigo_direction=False
                )
            )

        Zmid = (abs(ZM1) + abs(ZM3)) / 2  # ref. point on x-axis with respective radius

        surface = SurfLine(
            line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface

    # Inlined from Methods.Slot.SlotM14.is_airgap_active
    def is_airgap_active(self, lam: Lamination | Notch | None = None) -> bool:
        """Return True if a part or the full active surface is in the airgap

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        is_airgap_active : bool
            True if a part or the full active surface is in the airgap
        """

        return self.comp_height_active(lam=lam) > self.H0

    # Inlined from Methods.Slot.SlotM14.is_full_pitch_active
    def is_full_pitch_active(self) -> bool:
        """Returns True if the active surface angular width
        matches the slot pitch (like SlotM17 or SlotM18)
        (used to set Boundary conditions in FEMM airgap)

        Parameters
        ----------
        self : SlotM14
            A SlotM14 object

        Returns
        -------
        is_full_pitch_active : bool
            True if the active surface angular width matches the slot pitch
        """

        return self.W1 == 2 * np.pi / self.Zs

    # Inlined from Methods.Slot.SlotM14.plot_schematics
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
        self : SlotM14
            A SlotM14 object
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
            slot = type(self)(
                Zs=4, W0=np.pi / 8, H0=0.02, H1=0.02, W1=np.pi / 8 * 0.75, Rtopm=0.06
            )
            lam = LamSlot(
                Rint=0.1, Rext=0.135, is_internal=True, is_stator=False, slot=slot
            )
            if is_return_default:
                return lam
            else:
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
            Rbo = self.get_Rbo(lam=lam)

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
                R = Rbo + sign * self.H0 * 1.1
                line = Arc1(
                    begin=R * np.exp(-1j * self.W0 / 2),
                    end=R * np.exp(1j * self.W0 / 2),
                    radius=R,
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W0",
                    offset_label=-1 * sign * self.H0 * 0.3
                    + 1j * point_dict["ZM4"].imag * 0.3,
                    fontsize=SC_FONT_SIZE,
                )
                # W1
                R = self.get_Rbo(lam=lam) + sign * (self.H0 - self.H1 * 1.5)
                line = Arc1(
                    begin=R * np.exp(-1j * self.W1 / 2),
                    end=R * np.exp(1j * self.W1 / 2),
                    radius=R,
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W1",
                    offset_label=-1 * sign * self.H0 * 0.2,
                    fontsize=SC_FONT_SIZE,
                )
                # H0
                line = Segment(begin=point_dict["Z1"], end=point_dict["Z2"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H0",
                    offset_label=1j * point_dict["Z4"].imag * 0.1,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # H1
                line = Segment(begin=point_dict["ZM3"], end=point_dict["ZM4"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H1",
                    offset_label=1j * point_dict["Z4"].imag * 0.2,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # Rtopm
                line = Segment(begin=point_dict["Zc"], end=point_dict["ZM0"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="Rtopm",
                    offset_label=sign * self.Rtopm * 0.4
                    + 1j * point_dict["ZM4"].imag * 0.3,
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
                # Z1 Line
                line = Segment(begin=0, end=Rbo * 2 * np.exp(-1j * self.W0 / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Z2 Line
                line = Segment(begin=0, end=Rbo * 2 * np.exp(1j * self.W0 / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # ZM1 Line
                line = Segment(begin=0, end=Rbo * 2 * np.exp(-1j * self.W1 / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # ZM2 Line
                line = Segment(begin=0, end=Rbo * 2 * np.exp(1j * self.W1 / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Top arc
                line = Arc1(
                    begin=point_dict["Z1"],
                    end=point_dict["Z4"],
                    radius=self.get_Rbo(lam=lam),
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Magnet Arc
                line = Segment(begin=point_dict["Zc"], end=point_dict["ZM2"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=point_dict["Zc"], end=point_dict["ZM3"])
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
            W = point_dict["Z4"].imag * 1.2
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
