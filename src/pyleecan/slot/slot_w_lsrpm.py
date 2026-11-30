# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotWLSRPM.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import ParentMissingError, SLSRPMOutterError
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
from pyleecan.Functions_pydantic.utils.labels import WIND_LAB

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotWLSRPM(Slot):
    """Open Rectangular or trapezoidal slot with wedge

    Attributes
    ----------
    W1 : float
        Slot bottom side width.
        Unit: m; Default: 0.008; Minimum: 0
    W3 : float
        Tooth width
        Unit: m; Default: 0.0116; Minimum: 0
    H2 : float
        Slot height
        Unit: m; Default: 0.0148; Minimum: 0
    R1 : float
        Top radius
        Unit: m; Default: 0.00075; Minimum: 0
    H3 : float
        damper winding height
        Unit: m; Default: 0.001; Minimum: 0
    """

    IS_SYMMETRICAL: ClassVar = 1

    W1: float = Field(default=0.008, ge=0, json_schema_extra={"unit": "m"})
    """Slot bottom side width."""
    W3: float = Field(default=0.0116, ge=0, json_schema_extra={"unit": "m"})
    """Tooth width"""
    H2: float = Field(default=0.0148, ge=0, json_schema_extra={"unit": "m"})
    """Slot height """
    R1: float = Field(default=0.00075, ge=0, json_schema_extra={"unit": "m"})
    """Top radius"""
    H3: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """damper winding height"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotWLSRPM._comp_point_coordinate
    def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        point_dict: dict
            A dict of the slot coordinates
        """

        Rbo = self.get_Rbo(lam=lam)

        hsp = np.pi / self.Zs  # Half slot pitch

        # ZXt => Complex coordinate in the tooth ref
        # ZX => Complex coordinate in the slot ref
        y1t = self.W1 + self.W3 / 2
        # Point Zch slot midium high point
        Zch = Rbo + self.H2
        # Point Zcl slot midium low point
        Zcl = Rbo

        # relation bewteen the axis tooth and the axis slot
        Zcht = Zch * np.exp(1j * hsp)
        xcht = Zch * np.cos(hsp)
        ycht = Zch * np.sin(hsp)

        Zclt = Zcl * np.exp(1j * hsp)
        xclt = Zcl * np.cos(hsp)
        yclt = Zcl * np.sin(hsp)

        # Line Zch Zcl
        # y=-(xcht-xclt)/(ycht-yclt)*x+ycht+xcht*(xcht-xclt)/(ycht-yclt)

        # Z4
        x4t = (
            (self.W1 + self.W3 / 2 - ycht - xcht * (xcht - xclt) / (ycht - yclt))
            * -(ycht - yclt)
            / (xcht - xclt)
        )
        y4t = (
            -(xcht - xclt) / (ycht - yclt) * x4t
            + ycht
            + xcht * (xcht - xclt) / (ycht - yclt)
        )
        Z4t = x4t + 1j * y4t
        Z4 = Z4t * np.exp(-1j * hsp)
        # Z3
        x3t = x4t
        y3t = y4t - self.W1 + self.R1
        Z3t = x3t + 1j * y3t
        Z3 = Z3t * np.exp(-1j * hsp)
        # Z2
        x2t = x3t - self.R1
        y2t = self.W3 / 2
        Z2t = x2t + 1j * y2t
        Z2 = Z2t * np.exp(-1j * hsp)
        # Z1
        y1t = self.W3 / 2
        x1t = np.sqrt((Rbo) ** 2 - (y1t) ** 2)
        Z1t = x1t + 1j * y1t
        Z1 = Z1t * np.exp(-1j * hsp)

        # Z9 damper winding point

        x9t = x1t + self.H3
        y9t = self.W3 / 2
        Z9t = x9t + 1j * y9t
        Z9 = Z9t * np.exp(-1j * hsp)

        point_dict = {}
        # symetry
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        point_dict["Z9"] = Z9
        point_dict["Z10"] = Z9.conjugate()
        point_dict["Zcl"] = Rbo
        point_dict["Zcm"] = Rbo + self.H3
        point_dict["Zch"] = Rbo + self.H2
        point_dict["Zmid"] = (point_dict["Zcl"] + point_dict["Zch"]) / 2.0
        # Zc1
        xc1 = Z2.real
        yc1 = Z3.imag
        Zc1 = (xc1 + 1j * yc1).conjugate()

        point_dict["Zc1"] = Zc1

        return point_dict

    # Inlined from Methods.Slot.SlotWLSRPM.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the Slot.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of 5 Segments and 2 Arcs

        """

        Rbo = self.get_Rbo(lam=lam)

        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]
        Z9 = point_dict["Z9"]
        Z10 = point_dict["Z10"]

        # Creation of curve
        curve_list = []
        curve_list.append(Segment(begin=Z1, end=Z2))
        curve_list.append(
            Arc1(begin=Z2, end=Z3, radius=self.R1, is_trigo_direction=True)
        )
        curve_list.append(Segment(begin=Z3, end=Z4))
        curve_list.append(Segment(begin=Z4, end=Z5))
        curve_list.append(Segment(begin=Z5, end=Z6))
        curve_list.append(
            Arc1(begin=Z6, end=Z7, radius=self.R1, is_trigo_direction=True)
        )
        curve_list.append(Segment(begin=Z7, end=Z8))

        return curve_list

    # Inlined from Methods.Slot.SlotWLSRPM.build_geometry_active
    def build_geometry_active(
        self,
        Nrad: int,
        Ntan: int,
        is_simplified: bool = False,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ):
        """Split the slot active area in several zone

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
        is_simplified : bool
            boolean to specify if coincident lines are considered as one or different lines (Default value = False)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        surf_list:
            List of surface delimiting the active zone

        """
        lam = container_or_parent(self, lam, "lam")

        if lam_label is None:
            lam_label = lam.get_label()
        Rbo = self.get_Rbo(lam=lam)

        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]
        Z9 = point_dict["Z9"]
        Z10 = point_dict["Z10"]

        Zcl = point_dict["Zcl"]
        Zcm = point_dict["Zcm"]
        Zch = point_dict["Zch"]
        Zmid = point_dict["Zmid"]

        # Creation of curve
        surf_list = []
        if Nrad == 1 and Ntan == 2:
            # Part 1 (0,0)
            line1 = Segment(begin=Z3, end=Z4)
            line2 = Segment(begin=Z4, end=Zch)
            line3 = Segment(begin=Zch, end=Zcl)
            line4 = Arc1(begin=Zcl, end=Z1, radius=-Rbo, is_trigo_direction=False)
            line5 = Segment(begin=Z1, end=Z2)
            line6 = Arc1(begin=Z2, end=Z3, radius=self.R1, is_trigo_direction=True)
            point_ref = (Z3 + Z4 + Zch + Zcl + Z1 + Z2) / 6

            surface = SurfLine(
                line_list=[line1, line2, line3, line4, line5, line6],
                label=(lam_label + "_" + WIND_LAB + "_R0-T0-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

            # Part2 (0,1)
            line1 = Segment(begin=Zch, end=Z5)
            line2 = Segment(begin=Z5, end=Z6)
            line3 = Arc1(begin=Z6, end=Z7, radius=self.R1, is_trigo_direction=True)
            line4 = Segment(begin=Z7, end=Z8)
            line5 = Arc1(begin=Z8, end=Zcl, radius=-Rbo, is_trigo_direction=False)
            line6 = Segment(begin=Zcl, end=Zch)
            point_ref = (Zch + Z5 + Z6 + Z7 + Z8 + Zcl) / 6
            surface = SurfLine(
                line_list=[line1, line2, line3, line4, line5, line6],
                label=(lam_label + "_" + WIND_LAB + "_R0-T1-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

        if Nrad == 2 and Ntan == 2:
            # Part 1 (0,0)
            line1 = Segment(begin=Z3, end=Z4)
            line2 = Segment(begin=Z4, end=Zch)
            line3 = Segment(begin=Zch, end=Zcm)
            line4 = Arc1(
                begin=Zcm, end=Z9, radius=-(Rbo + self.H3), is_trigo_direction=False
            )
            line5 = Segment(begin=Z9, end=Z2)
            line6 = Arc1(begin=Z2, end=Z3, radius=self.R1, is_trigo_direction=True)
            point_ref = (Z3 + Z4 + Zch + Zcm + Z9 + Z2) / 6

            surface = SurfLine(
                line_list=[line1, line2, line3, line4, line5, line6],
                label=(lam_label + "_" + WIND_LAB + "_R0-T0-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

            # Part2 (0,1)
            line1 = Segment(begin=Zch, end=Z5)
            line2 = Segment(begin=Z5, end=Z6)
            line3 = Arc1(begin=Z6, end=Z7, radius=self.R1, is_trigo_direction=True)
            line4 = Segment(begin=Z7, end=Z10)
            line5 = Arc1(
                begin=Z10, end=Zcm, radius=-(Rbo + self.H3), is_trigo_direction=False
            )
            line6 = Segment(begin=Zcm, end=Zch)
            point_ref = (Zch + Z5 + Z6 + Z7 + Z10 + Zcm) / 6
            surface = SurfLine(
                line_list=[line1, line2, line3, line4, line5, line6],
                label=(lam_label + "_" + WIND_LAB + "_R0-T1-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

            # Part3 (1,1)
            line1 = Arc1(
                begin=Zcm, end=Z10, radius=Rbo + self.H3, is_trigo_direction=True
            )
            line2 = Segment(begin=Z10, end=Z8)
            line3 = Arc1(begin=Z8, end=Zcl, radius=-Rbo, is_trigo_direction=False)
            line4 = Segment(begin=Zcl, end=Zcm)
            point_ref = (Zcm + Z10 + Z8 + Zcl) / 4
            surface = SurfLine(
                line_list=[line1, line2, line3, line4],
                label=(lam_label + "_" + WIND_LAB + "_R1-T1-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

            # Part4 (1,0)
            line1 = Arc1(
                begin=Z9, end=Zcm, radius=Rbo + self.H3, is_trigo_direction=True
            )
            line2 = Segment(begin=Zcm, end=Zcl)
            line3 = Arc1(begin=Zcl, end=Z1, radius=-Rbo, is_trigo_direction=False)
            line4 = Segment(begin=Z1, end=Z9)
            point_ref = (Z9 + Zcm + Zcl + Z1) / 4
            surface = SurfLine(
                line_list=[line1, line2, line3, line4],
                label=(lam_label + "_" + WIND_LAB + "_R1-T0-S0"),
                point_ref=point_ref,
            )
            surf_list.append(surface)

        else:  # Default : only one zone
            curve_list = self.build_geometry(lam=lam)

            # Add a line to close the winding area
            lines: list[Line] = [
                Arc1(
                    begin=curve_list[-1].end,
                    end=curve_list[0].begin,
                    radius=-Rbo,
                    is_trigo_direction=False,
                )
            ]
            lines.extend(curve_list)
            surface = SurfLine(
                line_list=lines,
                label=lam_label + "_" + WIND_LAB + "_R0-T0-S0",
                point_ref=Zmid,
            )
            surf_list.append(surface)

        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)
        return surf_list

    # Inlined from Methods.Slot.SlotWLSRPM.check
    def check(self, lam: Lamination | Notch | None = None) -> None:
        """Check that the SlotW16 object is correct

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        None

        Raises
        -------

        """

        if self.is_outwards(lam=lam):
            raise SLSRPMOutterError("Slot Type LSRPM can’t be used on outer lamination")

    # Inlined from Methods.Slot.SlotWLSRPM.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotWLSRPM：
            A SlotWLSRPM： object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo(lam=lam)
        return 2 * (np.pi / self.Zs - np.arcsin(self.W3 / 2 / Rbo))

    # Inlined from Methods.Slot.SlotWLSRPM.comp_height
    def comp_height(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        return self.H2

    # Inlined from Methods.Slot.SlotWLSRPM.comp_height_damper
    def comp_height_damper(self) -> float:
        """Compute the height of the damper winding area

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object

        Returns
        -------
        Hwind: float
            Height of the damper winding area [m]

        """

        return self.H3

    # Inlined from Methods.Slot.SlotWLSRPM.comp_height_wind
    def comp_height_wind(self) -> float:
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        return self.H2 - self.H3

    # Inlined from Methods.Slot.SlotWLSRPM.get_surface_active
    def get_surface_active(
        self,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ) -> Surface:
        """Return the full winding surface

        Parameters
        ----------
        self : SlotWLSRPM
            A SlotWLSRPM object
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
        surf_wind: Surface
            Surface corresponding to the Winding Area
        """

        # get the name of the lamination
        st = self.get_name_lam(lam=lam, lam_label=lam_label)

        # Create curve list
        curve_list = self.build_geometry(lam=lam)
        curve_list.append(
            Arc1(
                begin=curve_list[-1].get_end(),
                end=curve_list[0].get_begin(),
                radius=-self.get_Rbo(lam=lam),
                is_trigo_direction=False,
            )
        )

        # Create surface
        if self.is_outwards(lam=lam):
            Zmid = self.get_Rbo(lam=lam) + self.H2 / 2
        else:
            Zmid = self.get_Rbo(lam=lam) - self.H2 / 2
        surface = SurfLine(
            line_list=curve_list, label="Wind_" + st + "_R0_T0_S0", point_ref=Zmid
        )

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface

    # Inlined from Methods.Slot.SlotWLSRPM.plot_schematics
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
        self : SlotWLSRPM
            A SlotWLSRPM object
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
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        -------
        lam : LamSlot
            Default lamination used for the schematics
        """
        lam = container_or_parent(self, lam, "lam")

        # Use some default parameter
        if is_default:
            slot = type(self)(
                Zs=12, W1=8e-3, W3=11.6e-3, H2=14.8e-3, R1=0.75e-3, H3=2e-3
            )
            lam = LamSlot(
                Rint=50.7e-3,
                Rext=72.5e-3,
                is_internal=False,
                is_stator=True,
                L1=0.95,
                Nrvd=0,
                Wrvd=0,
                slot=slot,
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
                sign = 1
            else:
                sign = -1
            sp = 2 * np.pi / self.Zs  # Slot pitch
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
                # W1
                line = Segment(
                    begin=point_dict["Z4"] + 0.005 - 1j * 0.002,
                    end=point_dict["Z2"] + 0.005 - 1j * 0.002,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W1",
                    offset_label=self.H3 * 5,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # W3
                line = Segment(
                    begin=point_dict["Z2"],
                    end=point_dict["Z2"]
                    + self.W3 * np.exp(1j * -(np.pi / 2 + 15 / 180 * np.pi)),
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W3",
                    offset_label=-1j * 0.01,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )

                # H2
                line = Segment(begin=point_dict["Zch"], end=point_dict["Zcl"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H2",
                    offset_label=-1j * self.H3 * 3,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # H3
                line = Segment(
                    begin=point_dict["Zcm"] + 1j * 0.003 - 0.0001,
                    end=point_dict["Zcl"] + 1j * 0.003 - 0.0001,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H3",
                    offset_label=-self.H3 * 2 + 1j * self.H3 * 2,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )

                # R1
                line = Segment(begin=point_dict["Zc1"], end=point_dict["Z7"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    label="R1",
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    offset_label=self.H3 * 0.8,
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
                # damper arc
                line = Arc1(
                    begin=point_dict["Z9"],
                    end=point_dict["Z10"],
                    radius=self.get_Rbo(lam=lam),
                    is_trigo_direction=True,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

            if type_add_active == 1:
                self.plot_active(
                    fig=fig,
                    is_show_fig=False,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )
            elif type_add_active == 2:
                self.plot_active(
                    fig=fig,
                    is_show_fig=False,
                    enforced_default_color=self.MAGNET_COLOR,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )

            # Zooming and cleaning
            W = (point_dict["Zch"] * np.exp(1j * sp)).imag
            Rint = min(point_dict["Z2"].real, point_dict["Z1"].real)
            Rext = max(point_dict["Z2"].real, point_dict["Z1"].real)

            ax.axis("equal")
            ax.set_xlim(Rint, Rext)
            ax.set_ylim(-W * 0.9, W * 0.7)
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
