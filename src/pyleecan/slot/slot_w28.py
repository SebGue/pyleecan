# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotW28.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from pydantic import Field

from pyleecan.classes_common.errors import (
    ParentMissingError,
    S28_R1R1CheckError,
    S28_R1W3CheckError,
    S28_RboW0CheckError,
    S28_ZsCheckError,
)
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.geometry.arc1 import Arc1
from pyleecan.Classes_pydantic.geometry.arc3 import Arc3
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
from pyleecan.Functions_pydantic.utils.labels import DRAW_PROP_LAB, SOP_LAB, WIND_LAB

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotW28(Slot):
    """SlotW28

    Attributes
    ----------
    W0 : float
        Slot isthmus width.
        Unit: m; Default: 0.0122; Minimum: 0
    H0 : float
        Slot isthmus height.
        Unit: m; Default: 0.001; Minimum: 0
    R1 : float
        Slot edge radius
        Unit: m; Default: 0.003; Minimum: 0
    W3 : float
        Tooth width
        Unit: m; Default: 0.005; Minimum: 0
    H3 : float
        Tooth height
        Unit: m; Default: 0.003; Minimum: 0
    """

    IS_SYMMETRICAL: ClassVar = 1

    W0: float = Field(default=0.0122, ge=0, json_schema_extra={"unit": "m"})
    """Slot isthmus width."""
    H0: float = Field(default=0.001, ge=0, json_schema_extra={"unit": "m"})
    """Slot isthmus height."""
    R1: float = Field(default=0.003, ge=0, json_schema_extra={"unit": "m"})
    """Slot edge radius"""
    W3: float = Field(default=0.005, ge=0, json_schema_extra={"unit": "m"})
    """Tooth width"""
    H3: float = Field(default=0.003, ge=0, json_schema_extra={"unit": "m"})
    """Tooth height"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotW28._comp_line_dict
    def _comp_line_dict(self, lam: Lamination | Notch | None = None) -> dict:
        """Define a dictionnary of the lines to draw the slot
        If a line has begin==end, it is replaced by "None" (dict has always the same number of keys)

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        line_dict: dict
            Dictionnary of the slot lines (key: line name, value: line object)
        """

        if self.is_outwards(lam=lam):
            rot_sign = 1  # Rotation direction for Arc1
        else:  # inward slot
            rot_sign = -1  # Rotation direction for Arc1
        point_dict = self._comp_point_coordinate(lam=lam)
        Z1 = point_dict["Z1"]
        Z2 = point_dict["Z2"]
        Z3 = point_dict["Z3"]
        Z4 = point_dict["Z4"]
        Z5 = point_dict["Z5"]
        Z6 = point_dict["Z6"]
        Z7 = point_dict["Z7"]
        Z8 = point_dict["Z8"]

        # Creation of curve
        line_dict = {}
        if self.H0 > 0:
            line_dict["1-2"] = Segment(begin=Z1, end=Z2)
        else:
            line_dict["1-2"] = None
        line_dict["2-3"] = Arc1(
            begin=Z2,
            end=Z3,
            radius=rot_sign * self.R1,
            is_trigo_direction=self.is_outwards(lam=lam),
        )
        line_dict["3-4"] = Segment(begin=Z3, end=Z4)
        line_dict["4-5"] = Arc3(
            begin=Z4, end=Z5, is_trigo_direction=self.is_outwards(lam=lam)
        )
        line_dict["5-6"] = Segment(begin=Z5, end=Z6)
        line_dict["6-7"] = Arc1(
            begin=Z6,
            end=Z7,
            radius=rot_sign * self.R1,
            is_trigo_direction=self.is_outwards(lam=lam),
        )
        if self.H0 > 0:
            line_dict["7-8"] = Segment(begin=Z7, end=Z8)
        else:
            line_dict["7-8"] = None

        # Closing Arc (Rbo)
        line_dict["8-1"] = Arc1(
            begin=Z8, end=Z1, radius=-self.get_Rbo(lam=lam), is_trigo_direction=False
        )

        # Closing Active part
        line_dict["2-7"] = Segment(begin=Z2, end=Z7)
        line_dict["7-2"] = Segment(begin=Z7, end=Z2)

        return line_dict

    # Inlined from Methods.Slot.SlotW28._comp_point_coordinate
    def _comp_point_coordinate(self, lam: Lamination | Notch | None = None) -> dict:
        """Compute the point coordinates needed to plot the Slot.

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        point_dict: dict
            A dict of the slot point coordinates
        """
        Rbo = self.get_Rbo(lam=lam)

        # alpha is the angle to rotate Z0 so ||Z1,Z8|| = W0
        alpha = float(np.arcsin(self.W0 / (2 * Rbo)))
        slot_pitch = 2 * np.pi / self.Zs

        # comp point coordinate (in complex)
        Z0 = Rbo * np.exp(1j * 0)
        Z8 = Z0 * np.exp(-1j * alpha)

        if self.is_outwards(lam=lam):
            Z7 = Z8 + self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * np.exp(1j * slot_pitch / 2)
            Z8 = Z8 * np.exp(1j * slot_pitch / 2)
            # Z7 = x7 + 1j*y7
            # Z6 = x + 1j * W3/2
            # C2,Z6 _|_ Z6,Z5 => Re(C2) = Re(Z6)
            # ||Z6,zc2|| = R1 => Zc2 = x + 1j*(W3/2+R1)
            # ||Z7,zc2||² = R1² => (x7-x)²+ (y7-(W3/2+R1))² = R1²

            # x² - 2*x7 x + (x7²+(y7-(W3/2+R1))²-R1²) = 0
            # D = 4*x7² - 4*(x7²+(y7-(W3/2+R1))²-R1²) = -4((y7-(W3/2+R1))²-R1²)
            # x = x7 + sqrt(-4((y7-(W3/2+R1))²-R1²))/2
            Z6 = (
                Z7.real
                + np.sqrt(
                    -4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)
                )
                / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 + self.H3
            rot_sign = 1
        else:  # inward slot
            Z7 = Z8 - self.H0
            # Rotation to get the tooth on X axis
            Z7 = Z7 * np.exp(1j * slot_pitch / 2)
            Z8 = Z8 * np.exp(1j * slot_pitch / 2)
            Z6 = (
                Z7.real
                - np.sqrt(
                    -4 * ((Z7.imag - (self.W3 / 2.0 + self.R1)) ** 2 - self.R1**2)
                )
                / 2
                + 1j * self.W3 / 2.0
            )
            Z5 = Z6 - self.H3
            rot_sign = -1

        # Tooth ref to slot
        Z1, Z2, Z3, Z4 = (
            Z8 * np.exp(-1j * slot_pitch / 2),
            Z7 * np.exp(-1j * slot_pitch / 2),
            Z6 * np.exp(-1j * slot_pitch / 2),
            Z5 * np.exp(-1j * slot_pitch / 2),
        )

        point_dict = {}
        point_dict["Z1"] = Z1
        point_dict["Z2"] = Z2
        point_dict["Z3"] = Z3
        point_dict["Z4"] = Z4
        # symetry
        point_dict["Z5"] = Z4.conjugate()
        point_dict["Z6"] = Z3.conjugate()
        point_dict["Z7"] = Z2.conjugate()
        point_dict["Z8"] = Z1.conjugate()
        # Center
        A = Arc1(
            begin=Z2,
            end=Z3,
            radius=rot_sign * self.R1,
            is_trigo_direction=self.is_outwards(lam=lam),
        )
        point_dict["Zc1"] = A.get_center()
        point_dict["Zc2"] = (point_dict["Z4"] + point_dict["Z5"]) / 2
        point_dict["Zc3"] = point_dict["Zc1"].conjugate()
        return point_dict

    # Inlined from Methods.Slot.SlotW28.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve in
        the list

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of 4 Segment and 3 Arc1

        """

        line_dict = self._comp_line_dict(lam=lam)

        curve_list = [
            line_dict["1-2"],
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-8"],
        ]
        return [line for line in curve_list if line is not None]

    # Inlined from Methods.Slot.SlotW28.check
    def check(self, lam: Lamination | Notch | None = None) -> None:
        """Check that the SlotW28 object is correct

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        None

        Raises
        -------
        S28_RboW0CheckError
            You must have W0/2 < Rbo
        S28_R1W3CheckError
            W3 is too high comparing to the lamination bore radius (Rbo)
        S28_ZsCheckError
            There are too many slots to match W3 and R1
        """

        Rbo = self.get_Rbo(lam=lam)

        #    if self.R1 * 2 <= self.W0:
        #        raise S28_WCheckError("You must have W0 < 2*R1")

        if self.W0 * 0.5 / Rbo >= 1:
            raise S28_RboW0CheckError("You must have W0/2 < Rbo")

        if self.is_outwards(lam=lam):
            R1 = Rbo + self.H0 + self.R1
        else:
            R1 = Rbo - self.H0

        if self.W3 * 0.5 / R1 >= 1:
            raise S28_R1W3CheckError(
                "W3 is too high comparing to the lamination bore radius (Rbo)"
            )

        if self.R1 / R1 >= 1:
            raise S28_R1R1CheckError(
                "R1 is too high comparing to the lamination bore radius (Rbo)"
            )

        alpha = 2 * np.arcsin((2 * self.R1 + self.W3) * 0.5 / R1)

        if alpha > 2 * np.pi / self.Zs:
            raise S28_ZsCheckError("There are too many slots to match W3 and R1")

    # Inlined from Methods.Slot.SlotW28.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """
        Rbo = self.get_Rbo(lam=lam)

        return float(2 * np.arcsin(self.W0 / (2 * Rbo)))

    # Inlined from Methods.Slot.SlotW28.comp_height
    def comp_height(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """
        Rbo = self.get_Rbo(lam=lam)

        point_dict = self._comp_point_coordinate(lam=lam)
        Z5 = point_dict["Z5"]
        if self.is_outwards(lam=lam):
            Ztan2 = Z5 + Z5.imag * (1 - 1j)
            return Ztan2.real - Rbo
        else:
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
            return Rbo - Ztan2.real

    # Inlined from Methods.Slot.SlotW28.comp_height_active
    def comp_height_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the height of the winding area

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the winding area [m]

        """

        point_dict = self._comp_point_coordinate(lam=lam)
        Z2 = point_dict["Z2"]
        Z5 = point_dict["Z5"]
        Z7 = point_dict["Z7"]
        if self.is_outwards(lam=lam):
            Ztan2 = Z5 + Z5.imag * (-1 - 1j)
        else:
            Ztan2 = Z5 + Z5.imag * (+1 - 1j)
        Ztan1 = (Z2 + Z7) / 2.0

        return abs(Ztan2 - Ztan1)

    # Inlined from Methods.Slot.SlotW28.comp_surface
    def comp_surface(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        return self.comp_surface_active(lam=lam) + self.comp_surface_opening(lam=lam)

    # Inlined from Methods.Slot.SlotW28.comp_surface_opening
    def comp_surface_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the Slot total surface (by analytical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]

        """
        Rbo = self.get_Rbo(lam=lam)

        S1 = self.H0 * self.W0

        # The bottom is an arc
        alpha = self.comp_angle_opening(lam=lam)
        Sarc = (Rbo**2.0) / 2.0 * (alpha - np.sin(alpha))

        # Because Slamination = S - Zs * Sslot
        if self.is_outwards(lam=lam):
            return S1 - Sarc
        else:
            return S1 + Sarc

    # Inlined from Methods.Slot.SlotW28.get_surface_active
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
        self : SlotW28
            A SlotW28 object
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
        lam = container_or_parent(self, lam, "lam")
        # Create curve list
        line_dict = self._comp_line_dict(lam=lam)
        curve_list: list[Line] = [
            line_dict["2-3"],
            line_dict["3-4"],
            line_dict["4-5"],
            line_dict["5-6"],
            line_dict["6-7"],
            line_dict["7-2"],
        ]
        curve_list = [line for line in curve_list if line is not None]

        # Only the closing arc (7-2) needs to be drawn (in FEMM)
        for curve in curve_list[:-1]:
            if curve.prop_dict is None:
                curve.prop_dict = {}
            curve.prop_dict.update({DRAW_PROP_LAB: False})

        # Create surface
        if self.is_outwards(lam=lam):
            Zmid = self.get_Rbo(lam=lam) + self.H0 + self.R1 + self.H3 / 2
        else:
            Zmid = self.get_Rbo(lam=lam) - self.H0 - self.R1 - self.H3 / 2
        if lam_label is None:
            lam_label = lam.get_label()
        label = lam_label + "_" + WIND_LAB + "_R0-T0-S0"
        surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface

    # Inlined from Methods.Slot.SlotW28.get_surface_opening
    def get_surface_opening(
        self,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ) -> list:
        """Return the list of surfaces defining the opening area of the Slot

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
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
        surf_list : list
            list of surfaces objects
        """
        lam = container_or_parent(self, lam, "lam")

        # H0=0 no opening
        if self.H0 == 0:
            return []

        # Create curve list
        line_dict = self._comp_line_dict(lam=lam)
        curve_list: list[Line] = [
            line_dict["1-2"],
            line_dict["2-7"],
            line_dict["7-8"],
            line_dict["8-1"],
        ]
        curve_list = [line for line in curve_list if line is not None]

        # Only the closing arc (8-1) needs to be drawn (in FEMM)
        for curve in curve_list[:-1]:
            if curve.prop_dict is None:
                curve.prop_dict = {}
            curve.prop_dict.update({DRAW_PROP_LAB: False})

        # Create surface
        if self.is_outwards(lam=lam):
            Zmid = self.get_Rbo(lam=lam) + self.H0 / 2
        else:
            Zmid = self.get_Rbo(lam=lam) - self.H0 / 2
        if lam_label is None:
            lam_label = lam.get_label()
        label = lam_label + "_" + SOP_LAB + "_R0-T0-S0"
        surface = SurfLine(line_list=curve_list, label=label, point_ref=Zmid)

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return [surface]

    # Inlined from Methods.Slot.SlotW28.plot_schematics
    def plot_schematics(
        self,
        is_default: bool = False,
        is_return_default: bool = False,
        is_add_point_label: bool = False,
        is_add_schematics: bool = True,
        is_add_main_line: bool = True,
        type_add_active: int = 1,
        save_path: str | None = None,
        is_show_fig: bool = True,
        fig: Figure | None = None,
        ax: Axes | None = None,
        lam: Lamination | None = None,
    ) -> tuple[Figure, Axes] | Lamination:
        """Plot the schematics of the slot

        Parameters
        ----------
        self : SlotW28
            A SlotW28 object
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
            0: No active surface, 1: active surface as winding, 2: active surface as magnet, 3: active surface as winding + wedges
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
            slot = type(self)(Zs=16, H0=10e-3, W0=20e-3, R1=10e-3, H3=60e-3, W3=20e-3)
            lam = LamSlot(
                Rint=0.135, Rext=0.3, is_internal=False, is_stator=True, slot=slot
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
            Rbo = self.get_Rbo(lam=lam)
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
                # W0
                line = Segment(begin=point_dict["Z1"], end=point_dict["Z8"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W0",
                    offset_label=-self.H0 * 1.3,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # H0
                line = Segment(
                    begin=point_dict["Z1"] * np.exp(1j * sp),
                    end=point_dict["Z2"] * np.exp(1j * sp),
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="H0",
                    offset_label=-1j * self.H0 * 0.8,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # W3
                line = Segment(
                    begin=(point_dict["Z5"] + point_dict["Z6"]) / 2,
                    end=(
                        point_dict["Z4"] * np.exp(1j * sp)
                        + point_dict["Z3"] * np.exp(1j * sp)
                    )
                    / 2,
                )
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    label="W3",
                    offset_label=self.H0 * 0.4,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # H3
                line = Segment(begin=point_dict["Z3"], end=point_dict["Z4"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    label="H3",
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    offset_label=1j * self.W0 * 0.3,
                    is_arrow=True,
                    fontsize=SC_FONT_SIZE,
                )
                # R1
                line = Segment(begin=point_dict["Zc3"], end=point_dict["Z7"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    label="R1",
                    color=ARROW_COLOR,
                    linewidth=ARROW_WIDTH,
                    offset_label=self.H0 * 0.8,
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
                # Top arc
                line = Arc1(
                    begin=point_dict["Z1"],
                    end=point_dict["Z8"],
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
                # Tooth axis
                line = Segment(begin=0, end=lam.Rext * 1.5 * np.exp(1j * sp / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=0, end=lam.Rext * 1.5 * np.exp(-1j * sp / 2))
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                # Radius lines
                line = Segment(begin=point_dict["Z4"], end=point_dict["Z5"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=point_dict["Zc1"], end=point_dict["Z2"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=point_dict["Zc1"], end=point_dict["Z3"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=point_dict["Zc3"], end=point_dict["Z6"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )
                line = Segment(begin=point_dict["Zc3"], end=point_dict["Z7"])
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

            if type_add_active in [1, 3]:  # Wind and Wedge
                is_add_wedge = type_add_active == 3
                self.plot_active(
                    fig=fig,
                    ax=ax,
                    is_show_fig=False,
                    is_add_wedge=is_add_wedge,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )
            elif type_add_active == 2:  # Magnet
                self.plot_active(
                    fig=fig,
                    ax=ax,
                    is_show_fig=False,
                    enforced_default_color=self.MAGNET_COLOR,
                    lam=lam,
                    lam_label=None if lam is None else lam.get_label(is_add_id=False),
                )

            # Zooming and cleaning
            W = (point_dict["Z4"] * np.exp(1j * sp)).imag * 1.2
            Rint = min(point_dict["Z5"].real, point_dict["Z1"].real)
            Rext = max(point_dict["Z5"].real, point_dict["Z1"].real)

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
