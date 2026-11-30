# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/SlotUD.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

from pydantic import Field

from pyleecan.classes_common.errors import SlotCheckError
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.geometry.arc1 import Arc1
from pyleecan.Classes_pydantic.geometry.line import Line
from pyleecan.Classes_pydantic.geometry.segment import Segment
from pyleecan.Classes_pydantic.geometry.surf_line import SurfLine
from pyleecan.Classes_pydantic.slot.slot import Slot
from pyleecan.Functions_pydantic.utils.labels import SOP_LAB, WIND_LAB

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch


class SlotUD(Slot):
    """ "User defined" Slot from a line list.

    Attributes
    ----------
    line_list : [Line] or None
        list of line to draw the edges of the slot
        Default: []
    wind_begin_index : int or None
        Index of the first line to include in the winding
        Default: None
    wind_end_index : int or None
        Index of the last line to include in the winding
        Default: None
    type_line_wind : int
        0 to close winding with Segment, 1 for Arc1
        Default: 0; Minimum: 0; Maximum: 1
    name : str
        Name of the slot (for save)
        Default: ""
    """

    line_list: list[Line] = Field(default_factory=list)
    """list of line to draw the edges of the slot"""
    wind_begin_index: int | None = None
    """Index of the first line to include in the winding"""
    wind_end_index: int | None = None
    """Index of the last line to include in the winding"""
    type_line_wind: int = Field(default=0, ge=0, le=1)
    """0 to close winding with Segment, 1 for Arc1"""
    name: str = ""
    """Name of the slot (for save)"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.SlotUD.build_geometry
    def build_geometry(self, lam: Lamination | Notch | None = None) -> list:
        """Compute the curve (Line) needed to plot the object.
        The ending point of a curve is the starting point of the next curve
        in the list

        Parameters
        ----------
        self : SlotUD
            A SlotUD object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        curve_list: list
            A list of Segments

        """

        return [line.copy() for line in self.line_list]

    # Inlined from Methods.Slot.SlotUD.check
    def check(self, lam: Lamination | Notch | None = None) -> None:
        """Check that the SlotUD is correctly defined

        Parameters
        ----------
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)
        """

        if self.line_list is None:
            self.line_list = []

        if len(self.line_list) == 0:
            raise SlotCheckError("SlotUD must have at least one line")

        for ii in range(len(self.line_list) - 1):
            if (
                abs(self.line_list[ii].get_end() - self.line_list[ii + 1].get_begin())
                > 1e-6
            ):
                raise SlotCheckError(
                    "SlotUD line "
                    + str(ii)
                    + " and line "
                    + str(ii + 1)
                    + " doesn't match"
                )

        begin_id = self.wind_begin_index
        end_id = self.wind_end_index
        if begin_id is not None and end_id is not None:
            if begin_id > len(self.line_list):
                raise SlotCheckError(
                    "SlotUD wind_begin_index is greater than line_list length"
                )
            if end_id > len(self.line_list):
                raise SlotCheckError(
                    "SlotUD wind_end_index is greater than line_list length"
                )
            if begin_id > end_id:
                raise SlotCheckError(
                    "SlotUD wind_begin_index is greater than wind_end_index"
                )

    # Inlined from Methods.Slot.SlotUD.get_surface_active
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
        self : SlotUD
            A SlotUD object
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
        # get curve_list
        type_line_wind = self.type_line_wind
        if self.wind_begin_index is None and self.wind_end_index is None:
            # Winding not define, use complete surface
            line_list = self.build_geometry(lam=lam)
            type_line_wind = 1  # Enforce Arc1
        else:
            line_list = self.build_geometry(lam=lam)[
                self.wind_begin_index : self.wind_end_index
            ]

        # Add closing line
        if type_line_wind == 0:
            line_list.append(
                Segment(begin=line_list[-1].get_end(), end=line_list[0].get_begin())
            )
        else:
            line_list.append(
                Arc1(
                    begin=line_list[-1].get_end(),
                    end=line_list[0].get_begin(),
                    radius=-abs(line_list[-1].get_end()),
                    is_trigo_direction=False,
                )
            )

        if lam_label is None:
            lam_label = lam.get_label()
        label = lam_label + "_" + WIND_LAB + "_R0-T0-S0"
        surface = SurfLine(line_list=line_list, label=label)
        surface.comp_point_ref(is_set=True)

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return surface

    # Inlined from Methods.Slot.SlotUD.get_surface_opening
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
        self : SlotUD
            A SlotUD object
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

        # get curve_list
        line_list = self.build_geometry(lam=lam)
        curve_list_start = line_list[: self.wind_begin_index]
        curve_list_end = line_list[self.wind_end_index :]
        # Active Line
        Zb = curve_list_start[-1].get_end()
        Ze = curve_list_end[0].get_begin()
        if self.type_line_wind == 0:
            act_line = Segment(begin=Zb, end=Ze)
        else:
            act_line = Arc1(
                begin=Zb,
                end=Ze,
                radius=abs(Zb),
                is_trigo_direction=True,
            )
        bot_line = Arc1(
            begin=curve_list_end[-1].get_end(),
            end=curve_list_start[0].get_begin(),
            radius=-self.get_Rbo(lam=lam),
            is_trigo_direction=False,
        )

        curve_list = curve_list_start + [act_line] + curve_list_end + [bot_line]
        if lam_label is None:
            lam_label = lam.get_label()
        label = lam_label + "_" + SOP_LAB + "_R0-T0-S0"
        surface = SurfLine(line_list=curve_list, label=label)
        surface.comp_point_ref(is_set=True)

        # Apply transformation
        surface.rotate(alpha)
        surface.translate(delta)

        return [surface]

    # Inlined from Methods.Slot.SlotUD.set_from_point_list
    def set_from_point_list(
        self, point_list: list[complex], is_sym: bool = False
    ) -> None:
        """Set the line_list from a point list (connected by Segments)

        Parameters
        ----------
        self : SlotUD
            A SlotUD object
        point_list : [complex]
            List of complex coordinates
        is_sym : bool
            True to duplicate the point by symmetries
        """

        # Apply symmetry if needed
        Z_list = point_list.copy()
        if is_sym:
            for point in point_list[::-1]:
                Z_list.append(point.conjugate())

        # Creation of curve
        line_list = []
        for ii in range(len(Z_list) - 1):
            line_list.append(Segment(begin=Z_list[ii], end=Z_list[ii + 1]))

        self.line_list = line_list
