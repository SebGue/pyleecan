# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/Slot.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import numpy as np
from matplotlib.patches import Patch, Polygon
from pydantic import Field

from pyleecan.classes_common.errors import ParentMissingError
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.geometry.arc1 import Arc1
from pyleecan.Classes_pydantic.geometry.segment import Segment
from pyleecan.Classes_pydantic.geometry.surf_line import SurfLine
from pyleecan.Classes_pydantic.material.material import Material
from pyleecan.definitions import config_dict
from pyleecan.Functions_pydantic.Plot import dict_2D
from pyleecan.Functions_pydantic.utils.init_fig import init_fig
from pyleecan.Functions_pydantic.utils.labels import (
    BORE_LAB,
    BOUNDARY_PROP_LAB,
    DRAW_PROP_LAB,
    NO_LAM_LAB,
    TOOTH_LAB,
    WEDGE_LAB,
    WIND_LAB,
    YOKE_LAB,
    YSL_LAB,
    YSR_LAB,
)
from pyleecan.Functions_pydantic.Winding.gen_phase_list import gen_name

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.geometry.surface import Surface
    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.notch import Notch
    from pyleecan.Classes_pydantic.slot.slot_ud2 import SlotUD2


class Slot(LegacyModel):
    """Generic class for slot (abstract)

    Attributes
    ----------
    Zs : int
        slot number
        Default: 36; Minimum: 0
    wedge_mat : Material or None
        Material for the wedge, if None no wedge
        Default: None
    is_bore : bool
        True if the Slot is on the bore radius, False for yoke
        Default: True
    """

    KEY_COLOR: ClassVar[str] = config_dict["PLOT"]["COLOR_DICT"]["KEY_COLOR"]
    MAGNET_COLOR: ClassVar[str] = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]
    ROTOR_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["ROTOR_COLOR"]
    STATOR_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]
    PHASE_COLORS: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["PHASE_COLORS"]
    WEDGE_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"].get("WEDGE_COLOR", "y")

    Zs: int = Field(default=36, ge=0)
    """slot number"""
    wedge_mat: Material | None = None
    """Material for the wedge, if None no wedge"""
    is_bore: bool = True
    """True if the Slot is on the bore radius, False for yoke"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.Slot.build_geometry_active
    def build_geometry_active(
        self,
        Nrad: int,
        Ntan: int,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ):
        """Split the slot active area in several zone
        This method assume that the active area is centered on X axis and symetrical
        Otherwise a dedicated build_geometry_active method must be provided

        Parameters
        ----------
        self : Slot
            A Slot object
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangentiel layer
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

        assert Ntan in [1, 2]

        surf_act = self.get_surface_active(lam=lam, lam_label=lam_label)

        # Find the two intersection point with Ox axis
        inter_list = []
        for line in surf_act.get_lines():
            inter_list.extend(line.intersect_line(0, 100))
        # Remove/Merge intersection that are too close
        duplicate_list = []
        for ii in range(len(inter_list)):
            for jj in range(ii + 1, len(inter_list)):  # Avoid comparing twice
                if (
                    jj not in duplicate_list
                    and abs(inter_list[ii] - inter_list[jj]) < 1e-6
                ):
                    duplicate_list.append(jj)
        for duplicate in duplicate_list[::-1]:
            inter_list.pop(duplicate)

        assert len(inter_list) == 2, (
            "Can't find the two points of the intersection with 0x axis"
        )

        # Sort the intersection points (Ztan1 is closest to the bore)
        if abs(inter_list[0]) < abs(inter_list[1]) and self.is_outwards(lam=lam):
            Ztan1 = inter_list[0]
            Ztan2 = inter_list[1]
        elif abs(inter_list[0]) > abs(inter_list[1]) and self.is_outwards(lam=lam):
            Ztan1 = inter_list[1]
            Ztan2 = inter_list[0]
        elif abs(inter_list[0]) < abs(inter_list[1]) and not self.is_outwards(lam=lam):
            Ztan1 = inter_list[1]
            Ztan2 = inter_list[0]
        elif abs(inter_list[0]) > abs(inter_list[1]) and not self.is_outwards(lam=lam):
            Ztan1 = inter_list[0]
            Ztan2 = inter_list[1]

        # First Tan split
        tan_list = []
        if Ntan == 2:
            top_surf, bot_surf = surf_act.split_line(
                0, 100, is_join=True, prop_dict_join=None
            )
            tan_list.append(bot_surf)
            tan_list.append(top_surf)
        else:
            tan_list = [surf_act]

        # Rad split
        surf_list = []
        X_list = np.linspace(Ztan1, Ztan2, Nrad + 1, True).tolist()[1:-1]
        for ii in range(Ntan):
            surf = tan_list[ii]
            if Nrad > 1:
                for jj in range(Nrad - 1):
                    X = X_list[jj]
                    top_surf, bot_surf = surf.split_line(
                        X - 100j,
                        X + 100j,
                        is_join=True,
                        prop_dict_join=None,
                    )
                    if self.is_outwards(lam=lam):
                        surf_list.append(top_surf)
                        surf = bot_surf
                    else:
                        surf_list.append(bot_surf)
                        surf = top_surf
                # Add the last surface
                surf_list.append(surf)
            else:  # add the radial surfaces without any other cut
                surf_list.append(surf.copy())

        # Set all label
        if lam_label is None:
            lam_label = lam.get_label()
        self.set_label(surf_list, Nrad, Ntan, lam_label)

        # Apply transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list

    # Inlined from Methods.Slot.Slot.build_geometry_half_tooth
    def build_geometry_half_tooth(
        self,
        is_top: bool = False,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
    ) -> list:
        """Build the geometry of a Half Tooth

        Parameters
        ----------
        self : LamSlot
            a LamSlot object
        is_top : bool
            To select the part of the tooth (X>0 or X <0)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the half tooth including slot base

        """

        # getting Number of Slot
        Zs = self.Zs
        Rbo = self.get_Rbo(lam=lam)

        slot_list = self.build_geometry(lam=lam)
        top_list = []
        bot_list = []

        for line in slot_list:
            Zbegin = line.get_begin()
            Zend = line.get_end()
            # append line
            if np.imag(Zbegin) <= 0 and np.imag(Zend) <= 0:
                top_list.append(line)
            elif np.imag(Zbegin) >= 0 and np.imag(Zend) >= 0:
                bot_list.append(line)
            else:  # The line cross the X axis => split
                # Copy the line (split_half modify the object)
                line2 = type(line)(init_dict=line.as_dict())
                # Split the lines
                line.split_half(is_begin=True)
                line2.split_half(is_begin=False)
                if np.imag(Zbegin) < 0:
                    top_list.append(line)
                    bot_list.append(line2)
                else:
                    top_list.append(line2)
                    bot_list.append(line)

        # add bore lines
        Zbo = Rbo * np.exp(-1j * np.pi / Zs)
        if np.abs(Zbo - top_list[0].get_begin()) > 1e-6:
            top_list.insert(
                0,
                Arc1(
                    begin=Zbo,
                    end=top_list[0].get_begin(),
                    radius=Rbo,
                    prop_dict={BOUNDARY_PROP_LAB: BORE_LAB},
                ),
            )
        Zbo = Rbo * np.exp(1j * np.pi / Zs)
        if np.abs(Zbo - bot_list[-1].get_end()) > 1e-6:
            bot_list.append(
                Arc1(
                    begin=bot_list[-1].get_end(),
                    end=Zbo,
                    radius=Rbo,
                    prop_dict={BOUNDARY_PROP_LAB: BORE_LAB},
                )
            )

        # Select the lines to return
        if is_top:
            tooth_list = top_list
            T_angle = np.pi / Zs
        else:
            tooth_list = bot_list
            T_angle = -np.pi / Zs

        # rotate
        for line in tooth_list:
            line.rotate(alpha + T_angle)

        # translate
        for line in tooth_list:
            line.translate(delta)

        return tooth_list

    # Inlined from Methods.Slot.Slot.check
    def check(self, lam: Lamination | Notch | None = None):
        """Check that the Slot object is correct

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        None
        """
        pass

    # Inlined from Methods.Slot.Slot.comp_angle_active_eq
    def comp_angle_active_eq(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the equivalent angle of the active part of the slot
        (Ideal polar shape with the same surface and height)

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average angle of the slot [rad]

        """

        Swind = self.comp_surface_active(lam=lam)
        Hwind = self.comp_height_active(lam=lam)
        Rmw = self.comp_radius_mid_active(lam=lam)
        Rext = Rmw + Hwind / 2
        Rint = Rmw - Hwind / 2

        return Swind * 2 * np.pi / (np.pi * Rext**2 - np.pi * Rint**2)

    # Inlined from Methods.Slot.Slot.comp_angle_opening
    def comp_angle_opening(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average opening angle of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        alpha: float
            Average opening angle of the slot [rad]

        """

        line_list = self.build_geometry(lam=lam)
        Z1 = line_list[0].get_begin()
        Z2 = line_list[-1].get_end()

        return np.angle(Z2) - np.angle(Z1)

    # Inlined from Methods.Slot.Slot.comp_height
    def comp_height(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the height of the Slot.
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Htot: float
            Height of the slot [m]

        """

        Rbo = self.get_Rbo(lam=lam)

        surf = self.get_surface(lam=lam)

        point_list = surf.discretize(Ndisc)
        point_list = np.array(point_list)
        if self.is_outwards(lam=lam):
            return max(abs(point_list)) - Rbo
        else:
            return Rbo - min(abs(point_list))

    # Inlined from Methods.Slot.Slot.comp_height_active
    def comp_height_active(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the height of the active area

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the active area [m]

        """

        surf = self.get_surface_active(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )

        point_list = surf.discretize(Ndisc)
        point_list = abs(np.array(point_list))

        return max(point_list) - min(point_list)

    # Inlined from Methods.Slot.Slot.comp_height_opening
    def comp_height_opening(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the height of the opening area (Hslot - Hactive)

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Hwind: float
            Height of the opening area [m]

        """

        return self.comp_height(Ndisc=Ndisc, lam=lam) - self.comp_height_active(
            Ndisc=Ndisc, lam=lam
        )

    # Inlined from Methods.Slot.Slot.comp_radius
    def comp_radius(self, lam: Lamination | Notch | None = None):
        """Compute the radius of the min and max circle that contains the slot

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the slot [m]

        """

        Rbo = self.get_Rbo(lam=lam)

        H = self.comp_height(lam=lam)
        Hmag = self.comp_height_active(lam=lam)

        if H < Hmag:
            if self.is_outwards(lam=lam):
                return (Rbo - Hmag + H, Rbo + H)
            else:
                return (Rbo - H, Rbo + Hmag - H)
        else:
            if self.is_outwards(lam=lam):
                return (Rbo, Rbo + H)
            else:
                return (Rbo - H, Rbo)

    # Inlined from Methods.Slot.Slot.comp_radius_mid_active
    def comp_radius_mid_active(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the radius at the middle of the active part of the slot

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Rmw: float
            Mid active radius [m]

        """

        Rbo = self.get_Rbo(lam=lam)
        Hslot = self.comp_height(lam=lam)
        Hwind = self.comp_height_active(lam=lam)
        if self.is_outwards(lam=lam):
            return Rbo + Hslot - Hwind / 2
        else:
            return Rbo - Hslot + Hwind / 2

    # Inlined from Methods.Slot.Slot.comp_surface
    def comp_surface(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the Slot total surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot total surface [m**2]
        """

        surf = self.get_surface(lam=lam)
        return surf.comp_surface(Ndisc=Ndisc)

    # Inlined from Methods.Slot.Slot.comp_surface_active
    def comp_surface_active(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the Slot active surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot active surface [m**2]

        """

        surf = self.get_surface_active(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )

        return surf.comp_surface(Ndisc=Ndisc)

    # Inlined from Methods.Slot.Slot.comp_surface_opening
    def comp_surface_opening(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the Slot opening surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot opening surface [m**2]

        """

        surf_list = self.get_surface_opening(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S

    # Inlined from Methods.Slot.Slot.comp_surface_wedges
    def comp_surface_wedges(
        self, Ndisc: int = 200, lam: Lamination | Notch | None = None
    ) -> float:
        """Compute the Slot wedges surface (by numerical computation).
        Caution, the bottom of the Slot is an Arc

        Parameters
        ----------
        self : Slot
            A Slot object
        Ndisc : int
            Number of point to discretize the lines
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        S: float
            Slot wedges surface [m**2]

        """

        surf_list = self.get_surface_wedges(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )

        S = 0
        for surf in surf_list:
            S += surf.comp_surface(Ndisc=Ndisc)
        return S

    # Inlined from Methods.Slot.Slot.comp_width
    def comp_width(self, lam: Lamination | Notch | None = None) -> float:
        """Compute the average width of the Slot by dividing its surface by its height

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        W2: float
            Average width of the slot [m]
        """

        S = self.comp_surface(lam=lam)

        H = self.comp_height(lam=lam)

        return S / H

    # Inlined from Methods.Slot.Slot.comp_width_opening
    def comp_width_opening(
        self, is_curved: bool = False, lam: Lamination | None = None
    ) -> float:
        """Compute the average opening width of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
        is_curved : bool
            width opening curved or straight
        lam : Lamination
            Lamination of the slot (default: the parent of the slot)

        Returns
        -------
        W0: float
            Average opening width of the slot [m] or [rad]
        """
        lam = container_or_parent(self, lam, "lam")

        if is_curved:
            R = self.get_Rbo(lam=lam)
            alpha = self.comp_angle_opening(lam=lam)
            Zs = lam.get_Zs()
            return 2 * np.pi * R / Zs - alpha * R
        else:
            line_list = self.build_geometry(lam=lam)
            Z1 = line_list[0].get_begin()
            Z2 = line_list[-1].get_end()
            return abs(Z2 - Z1)

    # Inlined from Methods.Slot.Slot.convert_to_SlotUD2
    def convert_to_SlotUD2(
        self, lam: Lamination | Notch | None = None, lam_label: str | None = None
    ) -> SlotUD2:
        """Convert the slot to the equivalent SlotUD2

        Parameters
        ----------
        self : Slot
            a Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        new_slot : SlotUD2
            SlotUD2 version of the Slot
        """
        # Local import: avoids circular imports
        from pyleecan.Classes_pydantic.slot.slot_ud2 import SlotUD2

        new_slot = SlotUD2()
        new_slot.Zs = self.Zs
        new_slot.line_list = self.build_geometry(lam=lam)
        new_slot.active_surf = self.get_surface_active(lam=lam, lam_label=lam_label)
        new_slot.split_active_surf_dict = None

        return new_slot

    # Inlined from Methods.Slot.Slot.get_is_stator
    def get_is_stator(self, lam: Lamination | Notch | None = None) -> bool:
        """Return True if the parent lamination is stator and False if is a rotor

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        is_stator: bool
            True if the Lamination is a stator and False if not

        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            return lam.is_stator
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")

    # Inlined from Methods.Slot.Slot.get_name_lam
    def get_name_lam(
        self, lam: Lamination | None = None, lam_label: str | None = None
    ) -> str:
        """Return the name of the parent lamination

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination
            Lamination of the slot (default: the parent of the slot)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        name: string
            The name of the parent lamination

        """
        if lam_label is not None:
            return lam_label
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            return lam.get_label()
        else:
            return "NoLam"

    # Inlined from Methods.Slot.Slot.get_Rbo
    def get_Rbo(self, lam: Lamination | Notch | None = None) -> float:
        """Return the parent lamination bore radius

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        Rbo: float
            The parent lamination bore radius [m]

        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            if self.is_bore in [True, None]:
                return lam.get_Rbo()
            else:
                return lam.get_Ryoke()
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")

    # Inlined from Methods.Slot.Slot.get_surface
    def get_surface(self, lam: Lamination | Notch | None = None) -> SurfLine:
        """Returns the surface delimiting the slot

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        surface: SurfLine
            A SurfLine object representing the slot

        """
        Rbo = self.get_Rbo(lam=lam)
        curve_list = self.build_geometry(lam=lam)

        # Remove line overlapping with bore/yoke lines (for FEMM)
        for line in curve_list:
            if line.prop_dict is None:
                line.prop_dict = {}
            line.prop_dict[DRAW_PROP_LAB] = False

        # Add closing Arc
        Zbegin = curve_list[-1].get_end()
        Zend = curve_list[0].get_begin()
        curve_list.append(
            Arc1(begin=Zbegin, end=Zend, radius=-Rbo, is_trigo_direction=False)
        )

        surf = SurfLine(line_list=curve_list, label="Slot")
        surf.comp_point_ref(is_set=True)
        return surf

    # Inlined from Methods.Slot.Slot.get_surface_tooth
    def get_surface_tooth(
        self, lam: Lamination | None = None, lam_label: str | None = None
    ) -> SurfLine:
        """Returns the surface delimiting the tooth (including yoke part)

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination
            Lamination of the slot (default: the parent of the slot)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        surface: SurfLine
            A SurfLine object representing the slot

        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            Ryoke = lam.get_Ryoke()
        else:
            raise ParentMissingError("Error: The slot is not inside a Lamination")

        curve_list: list[Line] = []
        # tooth lines
        top_list = self.build_geometry_half_tooth(is_top=True, lam=lam)
        bot_list = self.build_geometry_half_tooth(is_top=False, lam=lam)
        # Yoke lines
        Z1 = Ryoke * np.exp(1j * np.pi / self.Zs)
        Z2 = Ryoke * np.exp(-1j * np.pi / self.Zs)
        curve_list.append(
            Segment(
                begin=top_list[-1].get_end(),
                end=Z1,
                prop_dict={BOUNDARY_PROP_LAB: YSL_LAB},
            )
        )
        if Ryoke > 0:
            curve_list.append(
                Arc1(
                    begin=Z1,
                    end=Z2,
                    radius=-Ryoke,
                    is_trigo_direction=False,
                    prop_dict={BOUNDARY_PROP_LAB: YOKE_LAB},
                )
            )
        curve_list.append(
            Segment(
                begin=Z2,
                end=bot_list[0].get_begin(),
                prop_dict={BOUNDARY_PROP_LAB: YSR_LAB},
            )
        )
        # Second half of the tooth
        curve_list.extend(bot_list)
        curve_list.extend(top_list)

        if lam is not None:
            if lam_label is None:
                lam_label = lam.get_label()
        else:
            lam_label = NO_LAM_LAB
        label = lam_label + "_" + TOOTH_LAB
        return SurfLine(line_list=curve_list, label=label)

    # Inlined from Methods.Slot.Slot.get_surface_wedges
    def get_surface_wedges(
        self,
        alpha: float = 0,
        delta: complex = 0,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ) -> list:
        """Return the list of surfaces defining the wedges area of the Slot

        Parameters
        ----------
        self : Slot
            A Slot object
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

        if hasattr(self, "wedge_type"):
            wedge_type = self.wedge_type
        else:
            wedge_type = 0

        if self.wedge_mat is None:
            return []  # No wedges

        # By default Wedge is the full opening surface
        if wedge_type == 0:
            surf_list = self.get_surface_opening(lam=lam, lam_label=lam_label)

        elif wedge_type == 1:
            surf_list = self.get_surface_wedge(lam=lam, lam_label=lam_label)

        else:
            raise NotImplementedError

        if lam is not None:
            # Adapt label
            if lam_label is None:
                lam_label = lam.get_label()
            for surf in surf_list:
                surf.label = lam_label + "_" + WEDGE_LAB + "_R0-T0-S0"

        # Apply transformation
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list

    # Inlined from Methods.Slot.Slot.is_airgap_active
    def is_airgap_active(self, lam: Lamination | Notch | None = None) -> bool:
        """Return True if a part or the full active surface is in the airgap

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        is_airgap_active : bool
            True if a part or the full active surface is in the airgap
        """

        return False

    # Inlined from Methods.Slot.Slot.is_full_pitch_active
    def is_full_pitch_active(self) -> bool:
        """Returns True if the active surface angular width
        matches the slot pitch (like SlotM17 or SlotM18)
        (used to set Boundary conditions in FEMM airgap)

        Parameters
        ----------
        self : Slot
            A Slot object

        Returns
        -------
        is_full_pitch_active : bool
            True if the active surface angular width matches the slot pitch
        """

        return False

    # Inlined from Methods.Slot.Slot.is_outwards
    def is_outwards(self, lam: Lamination | Notch | None = None) -> bool:
        """Return if the slot is outwards (on an external lamination) or inwards
        (on an internal lamination)

        Parameters
        ----------
        self : Slot
            A Slot object
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        is_outwards: bool
            True if the Lamination is not internal and false if not
        """
        lam = container_or_parent(self, lam, "lam")
        if lam is not None:
            if self.is_bore in [True, None]:
                return lam.is_outwards()
            else:
                return not lam.is_outwards()
        else:
            raise ParentMissingError(
                "Error: The slot is not inside a Lamination or a Notch"
            )

    # Inlined from Methods.Slot.Slot.plot
    def plot(
        self,
        fig: Figure | None = None,
        ax: Axes | None = None,
        is_show_fig: bool = True,
        lam: Lamination | Notch | None = None,
    ) -> tuple[Figure, Axes]:
        """Plot the Slot in a matplotlib fig

        Parameters
        ----------
        self : Slot
            A Slot object
        fig :
            if None, open a new fig and plot, else add to the current
            one (Default value = None)
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """
        surf = self.get_surface(lam=lam)

        # Display the result
        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax)
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")
        ax.set_title("Slot")

        # Add the slot to the fig
        if self.get_is_stator:
            patches = surf.get_patches(color=self.STATOR_COLOR)
        else:
            patches = surf.get_patch(color=self.ROTOR_COLOR)
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")
        if is_show_fig:
            fig.show()
        return fig, ax

    # Inlined from Methods.Slot.Slot.plot_active
    def plot_active(
        self,
        wind_mat: np.ndarray | None = None,
        fig: Figure | None = None,
        ax: Axes | None = None,
        is_bar: bool = False,
        is_show_fig: bool = True,
        enforced_default_color: str | None = None,
        alpha: float = 0,
        delta: complex = 0,
        is_add_wedge: bool = False,
        lam: Lamination | Notch | None = None,
        lam_label: str | None = None,
    ):
        """Plot the active area of the lamination according to the wind_mat

        Parameters
        ----------
        self : Slot
            A Slot object
        wind_mat : numpy.ndarray
            A matrix [Nrad,Ntan,Zs,qs] representing the active (Default value = None)
        fig :
            if None, open a new fig and plot, else add to the current
            one (Default value = None)
        is_bar : bool
            To adapt the legend text for squirrel cage bar (Default value = False)
        is_show_fig : bool
            To call show at the end of the method
        enforced_default_color : str
            If not None enforce the active color (when wind_mat is None)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : Complex
            complex for translation (Default value = 0)
        is_add_wedge : bool
            True to add the wedges surfaces
        lam : Lamination or Notch, optional
            Lamination (or notch) holding the slot (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        None
        """

        if enforced_default_color is None:
            enforced_default_color = self.PHASE_COLORS[0]

        if wind_mat is None:  # Default : Only one zone monocolor
            Nrad, Ntan, qs = 1, 1, 1
            Zs = self.Zs
        else:
            (Nrad, Ntan, Zs, qs) = wind_mat.shape
        qs_name = gen_name(qs)

        surf_list = self.build_geometry_active(
            Nrad, Ntan, alpha=alpha, delta=delta, lam=lam, lam_label=lam_label
        )

        patches = []
        for ii in range(len(surf_list)):
            # Compute the coordinate for one zone
            point_list = []
            for curve in surf_list[ii].get_lines():
                point_list.extend(curve.discretize().tolist())
            point_list = np.array(point_list)

            for jj in range(Zs):
                if wind_mat is None or len(surf_list) != Ntan * Nrad:
                    x, y = point_list.real, point_list.imag
                    patches.append(
                        Polygon(list(zip(x, y)), color=enforced_default_color)
                    )
                else:
                    # print "Nrad, Ntan, Zs : "+str((ii%Nrad,ii/Nrad,jj))
                    color = self.get_color(wind_mat, ii % Nrad, ii // Nrad, jj)
                    x, y = point_list.real, point_list.imag
                    patches.append(Polygon(list(zip(x, y)), color=color))
                point_list = point_list * np.exp(1j * (2 * np.pi) / self.Zs)

        # Display the result
        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax=ax)
        ax.set_xlabel("[m]")
        ax.set_ylabel("[m]")
        ax.set_title("Winding Pattern")

        # Add wedges
        if is_add_wedge:
            # Add mp blanck wedge wedge for plot
            to_clean = False
            if self.wedge_mat is None:
                self.wedge_mat = Material()
                to_clean = True
            wedge_surf_list = self.get_surface_wedges(lam=lam, lam_label=lam_label)
            for surf in wedge_surf_list:
                for ii in range(Zs):
                    surf2 = surf.copy()
                    surf2.rotate(angle=ii * (2 * np.pi) / self.Zs)
                    surf2.plot(
                        fig=fig, ax=ax, color=self.WEDGE_COLOR, is_show_fig=False
                    )
            # Remove tmp blanck wedge
            if to_clean:
                self.wedge_mat = None

        # Add the magnet to the fig
        for patch in patches:
            ax.add_patch(patch)

        # Axis Setup
        ax.axis("equal")
        Rbo = self.get_Rbo(lam=lam)

        Lim = Rbo * 1.2
        ax.set_xlim(-Lim, Lim)
        ax.set_ylim(-Lim, Lim)

        # Legend setup
        if wind_mat is None or len(surf_list) != Ntan * Nrad:
            # No winding matrix => Only one zone
            if not is_bar and not ("Winding" in label_leg):
                # Avoid adding twice the same label
                patch_leg.append(Patch(color=self.PHASE_COLORS[0]))
                label_leg.append("Winding")
            elif is_bar and not ("Rotor bar" in label_leg):
                # Avoid adding twice the same label
                patch_leg.append(Patch(color=self.PHASE_COLORS[0]))
                label_leg.append("Rotor bar")
        else:  # Add every phase to the legend
            for ii in range(qs):
                if not ("Phase " + qs_name[ii] in label_leg):
                    # Avoid adding twice the same label
                    index = ii % len(self.PHASE_COLORS)
                    patch_leg.append(Patch(color=self.PHASE_COLORS[index]))
                    label_leg.append("Phase " + qs_name[ii])

        ax.legend(
            patch_leg,
            label_leg,
            prop={"family": dict_2D["font_name"], "size": dict_2D["font_size_legend"]},
        )

        for item in (
            [ax.xaxis.label, ax.yaxis.label]
            + ax.get_xticklabels()
            + ax.get_yticklabels()
        ):
            item.set_fontname(dict_2D["font_name"])
            item.set_fontsize(dict_2D["font_size_label"])
        ax.title.set_fontname(dict_2D["font_name"])
        ax.title.set_fontsize(dict_2D["font_size_title"])

        if is_show_fig:
            fig.show()
        return fig, ax

    @staticmethod
    def get_color(wind_mat, Nrad, Ntan, Zs):
        """Return the color (corresponding phase) for the zone (Nrad,Ntan,Zs)

        Parameters
        ----------
        wind_mat :
            A matrix [Nrad,Ntan,Zs,qs] representing the winding
        Nrad :
            Zone radial coordinate
        Ntan :
            Zone tagential coordinate
        Zs :
            Zone slot number coordinate

        Returns
        -------
        str
            color: Color of the zone

        """
        A = wind_mat[Nrad, Ntan, Zs, :]
        for zz in range(len(A)):
            if A[zz] != 0:
                return Slot.PHASE_COLORS[zz]
        return "w"  # If all the phase are at 0 : the zone is empty => white

    # Inlined from Methods.Slot.Slot.set_label
    def set_label(
        self, surf_list: list[Surface], Nrad: int, Ntan: int, lam_label: str
    ) -> None:
        """Set the normalized label on the active surface
        (internal method of build_geometry_active)

        Parameters
        ----------
        self : Slot
            A Slot object
        surf_list : [Surface]
            List of split active surface of the winding (for one slot)
        Nrad : int
            Number of radial layer
        Ntan : int
            Number of tangential layer
        lam_label : str
            Label of the lamination containing the slot
        """

        index = 0
        for jj in range(Ntan):
            for ii in range(Nrad):
                surf_list[index].label = (
                    lam_label + "_" + WIND_LAB + "_R" + str(ii) + "-T" + str(jj) + "-S0"
                )
                index += 1
