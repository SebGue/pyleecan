# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotM18_2.csv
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
)
from pyleecan.Functions_pydantic.utils.labels import (
    COND_BOUNDARY_PROP_LAB,
    WIND_LAB,
    YOKE_LAB,
    YSML_LAB,
    YSMR_LAB,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotM18_2(Slot):
    """Double Polar Ring magnet

    Attributes
    ----------
    H0_bore : float
        Height of the magnet near the bore
        Unit: m; Default: 0.001; Minimum: 0
    H0_gap : float
        Height of the magnet near the airgap
        Unit: m; Default: 0.001; Minimum: 0
    """

    IS_SYMMETRICAL: ClassVar = 1

    H0_bore: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Height of the magnet near the bore"""
    H0_gap: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Height of the magnet near the airgap"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotM18_2._comp_point_coordinate
    def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo(lam=lam)

        sp = 2 * np.pi / self.Zs
        Z1 = Rbo * np.exp(-1j * sp / 2)
        ZM1 = Rbo * np.exp(-1j * sp / 2)

        if self.is_outwards(lam=lam):
            ZM2 = (Rbo - self.H0_bore) * np.exp(-1j * sp / 2)
            ZM3 = (Rbo - self.H0_bore - self.H0_gap) * np.exp(-1j * sp / 2)
        else:  # inward slot
            ZM2 = (Rbo + self.H0_bore) * np.exp(-1j * sp / 2)
            ZM3 = (Rbo + self.H0_bore + self.H0_gap) * np.exp(-1j * sp / 2)

        point_dict = {}
        point_dict["Z1"] = Z1
        point_dict["ZM1"] = ZM1
        point_dict["ZM2"] = ZM2
        point_dict["ZM3"] = ZM3
        # symetry
        point_dict["Z2"] = Z1.conjugate()
        point_dict["ZM4"] = ZM3.conjugate()
        point_dict["ZM5"] = ZM2.conjugate()
        point_dict["ZM6"] = ZM1.conjugate()

        return point_dict

    # Inlined from Methods.Slot.SlotM18_2.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of one Arc

        """
        Rbo = self.get_Rbo(lam=lam)
        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]

        # Creation of curve
        curve_list = []
        curve_list.append(Arc1(begin=Z1, end=Z2, radius=Rbo, is_trigo_direction=True))

        return curve_list

    # Inlined from Methods.Slot.SlotM18_2.build_geometry_active
    def build_geometry_active(
        self,
        Nrad: int,
        Ntan: int,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ) -> list:
        """Split the slot active area in several zone

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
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
        surf_list: list
            List of surface delimiting the active zone

        """
        lam = container_or_parent(self, lam, "lam")

        # get the name of the lamination
        if lam_label is None:
            lam_label = lam.get_label()
        Rbo = self.get_Rbo(lam=lam)

        if Nrad == 1 and Ntan == 1:
            surf_list = [self.get_surface_active(lam=lam, lam_label=lam_label)]
            surf_list[0].label = lam_label + "_" + WIND_LAB + "_R0-T0-S0"
        elif Nrad == 2 and Ntan == 1:
            point_dict = self._comp_point_coordinate(lam=lam)
            ZM1 = point_dict["ZM1"]
            ZM2 = point_dict["ZM2"]
            ZM3 = point_dict["ZM3"]
            ZM4 = point_dict["ZM4"]
            ZM5 = point_dict["ZM5"]
            ZM6 = point_dict["ZM6"]

            # Bore Magnet
            surf_list = []
            curve_list: list[Line] = []
            curve_list.append(
                Segment(
                    begin=ZM1, end=ZM2, prop_dict={COND_BOUNDARY_PROP_LAB: YSMR_LAB}
                )
            )

            if self.is_outwards(lam=lam):
                curve_list.append(
                    Arc1(
                        begin=ZM2,
                        end=ZM5,
                        radius=(Rbo - self.H0_bore),
                        is_trigo_direction=True,
                    )
                )
            else:
                curve_list.append(
                    Arc1(
                        begin=ZM2,
                        end=ZM5,
                        radius=(Rbo + self.H0_bore),
                        is_trigo_direction=True,
                    )
                )

            curve_list.append(
                Segment(
                    begin=ZM5, end=ZM6, prop_dict={COND_BOUNDARY_PROP_LAB: YSML_LAB}
                )
            )

            if self.is_outwards(lam=lam):
                curve_list.append(
                    Arc1(begin=ZM6, end=ZM1, radius=-Rbo, is_trigo_direction=False)
                )
            else:
                curve_list.append(
                    Arc1(begin=ZM6, end=ZM1, radius=-Rbo, is_trigo_direction=False)
                )
            # If no lamination, BC is required on bore
            curve_list[-1].prop_dict = {COND_BOUNDARY_PROP_LAB: YOKE_LAB}

            Zmid = (abs(ZM1) + abs(ZM2)) / 2

            surf_list.append(
                SurfLine(
                    line_list=curve_list,
                    label=lam_label + "_" + WIND_LAB + "_R0-T0-S0",
                    point_ref=Zmid,
                )
            )

            # Airgap magnet
            curve_list = []
            curve_list.append(
                Segment(
                    begin=ZM2, end=ZM3, prop_dict={COND_BOUNDARY_PROP_LAB: YSMR_LAB}
                )
            )

            if self.is_outwards(lam=lam):
                curve_list.append(
                    Arc1(
                        begin=ZM3,
                        end=ZM4,
                        radius=(Rbo - self.H0_bore - self.H0_gap),
                        is_trigo_direction=True,
                    )
                )
            else:
                curve_list.append(
                    Arc1(
                        begin=ZM3,
                        end=ZM4,
                        radius=(Rbo + self.H0_bore + self.H0_gap),
                        is_trigo_direction=True,
                    )
                )

            curve_list.append(
                Segment(
                    begin=ZM4, end=ZM5, prop_dict={COND_BOUNDARY_PROP_LAB: YSML_LAB}
                )
            )

            if self.is_outwards(lam=lam):
                curve_list.append(
                    Arc1(
                        begin=ZM5,
                        end=ZM2,
                        radius=-Rbo + self.H0_bore,
                        is_trigo_direction=False,
                    )
                )
            else:
                curve_list.append(
                    Arc1(
                        begin=ZM5,
                        end=ZM2,
                        radius=-Rbo - self.H0_bore,
                        is_trigo_direction=False,
                    )
                )

            Zmid = (abs(ZM2) + abs(ZM3)) / 2

            surf_list.append(
                SurfLine(
                    line_list=curve_list,
                    label=lam_label + "_" + WIND_LAB + "_R1-T0-S0",
                    point_ref=Zmid,
                )
            )
        else:
            raise Exception(
                "Error Nrad=" + str(Nrad) + ", Ntan=" + str(Ntan) + ", is not available"
            )

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list

    # Inlined from Methods.Slot.SlotM18_2.check
    def check(self, lam: Lamination | Notch | None = None):
        """Check that the SlotM18_2 object is correct

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        None
        """
        pass

    # Inlined from Methods.Slot.SlotM18_2.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        return 2 * np.pi / self.Zs

    # Inlined from Methods.Slot.SlotM18_2.comp_height
    def comp_height(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return 0

    # Inlined from Methods.Slot.SlotM18_2.comp_height_active
    def comp_height_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the active area

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the active area [m]
        """

        return self.H0_bore + self.H0_gap

    # Inlined from Methods.Slot.SlotM18_2.comp_surface
    def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """

        return 0

    # Inlined from Methods.Slot.SlotM18_2.comp_surface_active
    def comp_surface_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot inner active surface (by analytical computation)

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Swind: float
            Slot inner active surface [m**2]

        """

        point_dict = self._comp_point_coordinate(lam=lam)
        ZM1 = point_dict["ZM1"]
        ZM3 = point_dict["ZM3"]

        R1 = abs(ZM1)
        R2 = abs(ZM3)

        S1 = np.pi * R1**2 / self.Zs
        S2 = np.pi * R2**2 / self.Zs

        return abs(S1 - S2)

    # Inlined from Methods.Slot.SlotM18_2.get_surface_active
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
        self : SlotM18_2
            A SlotM18_2 object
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
        ZM2 = point_dict["ZM3"]
        ZM3 = point_dict["ZM4"]
        ZM4 = point_dict["ZM6"]

        curve_list: list[Line] = []
        curve_list.append(Segment(begin=ZM1, end=ZM2))

        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(
                    begin=ZM2,
                    end=ZM3,
                    radius=(Rbo - self.H0_bore - self.H0_gap),
                    is_trigo_direction=True,
                )
            )
        else:
            curve_list.append(
                Arc1(
                    begin=ZM2,
                    end=ZM3,
                    radius=(Rbo + self.H0_bore + self.H0_gap),
                    is_trigo_direction=True,
                )
            )

        curve_list.append(Segment(begin=ZM3, end=ZM4))

        if self.is_outwards(lam=lam):
            curve_list.append(
                Arc1(begin=ZM4, end=ZM1, radius=-Rbo, is_trigo_direction=False)
            )
        else:
            curve_list.append(
                Arc1(begin=ZM4, end=ZM1, radius=-Rbo, is_trigo_direction=False)
            )

        Zmid = (abs(ZM1) + abs(ZM3)) / 2

        surface = SurfLine(
            line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        # init prop_dict
        for line in surface.line_list:
            line.prop_dict = {}

        return surface

    # Inlined from Methods.Slot.SlotM18_2.is_airgap_active
    def is_airgap_active(self, lam: Lamination | Notch | None = None) -> bool:
        """Return True if a part or the full active surface is in the airgap

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        is_airgap_active : bool
            True if a part or the full active surface is in the airgap
        """

        return True

    # Inlined from Methods.Slot.SlotM18_2.is_full_pitch_active
    def is_full_pitch_active(self) -> bool:
        """Returns True if the active surface angular width
        matches the slot pitch (like SlotM17 or SlotM18)
        (used to set Boundary conditions in FEMM airgap)

        Parameters
        ----------
        self : SlotM18_2
            A SlotM18_2 object

        Returns
        -------
        is_full_pitch_active : bool
            True if the active surface angular width matches the slot pitch
        """

        return True

    # Inlined from Methods.Slot.SlotM18_2.plot_schematics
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
        self : SlotM18_2
            A SlotM18_2 object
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
            slot = type(self)(Zs=16, H0=15e-3)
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
                # H0
                line = Segment(begin=point_dict["ZM3"], end=point_dict["ZM4"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H0",
                    offset_label=1j * self.H0 * 0.7,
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
                # Magnet separation lines
                for ii in range(self.Zs):
                    line = Segment(
                        begin=point_dict["ZM1"] * np.exp(1j * 2 * np.pi / self.Zs * ii),
                        end=point_dict["ZM2"] * np.exp(1j * 2 * np.pi / self.Zs * ii),
                    )
                    line.plot(
                        fig=fig,
                        ax=ax,
                        color="k",
                        linestyle="-",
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
            W = point_dict["ZM3"].imag * 3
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
