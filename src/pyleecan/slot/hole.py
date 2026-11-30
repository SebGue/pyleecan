# v2
# Experimental pydantic model generated from Generator/ClassesRef/Slot/Hole.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np
from matplotlib.patches import Patch
from pydantic import Field

from pyleecan.classes_common.errors import MagnetIndexError, ParentMissingError
from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.material.material import Material
from pyleecan.definitions import config_dict
from pyleecan.Functions_pydantic.utils.init_fig import init_fig
from pyleecan.Functions_pydantic.utils.labels import (
    BOUNDARY_PROP_LAB,
    HOLEM_LAB,
    HOLEV_LAB,
    VENT_LAB,
    YSL_LAB,
    YSR_LAB,
    decode_label,
    update_RTS_index,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from pyleecan.Classes_pydantic.machine.lamination import Lamination
    from pyleecan.Classes_pydantic.machine.magnet import Magnet


class Hole(LegacyModel):
    """Holes for lamination (abstract)

    Attributes
    ----------
    Zh : int
        Number of Hole around the circumference
        Default: 36; Minimum: 0
    mat_void : Material or None
        Material of the void part of the hole (Air in general)
        Default: Material()
    magnetization_dict_offset : dict or None
        Dictionary add an offset to the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Default: None
    Alpha0 : float
        Shift angle of the holes around circumference
        Unit: rad; Default: 0; Minimum: 0; Maximum: 6.29
    """

    MAGNET_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]
    ARROW_COLOR: ClassVar = config_dict["PLOT"]["COLOR_DICT"]["STATOR_COLOR"]

    Zh: int = Field(default=36, ge=0)
    """Number of Hole around the circumference"""
    mat_void: Material = Field(default_factory=lambda: Material())
    """Material of the void part of the hole (Air in general)"""
    magnetization_dict_offset: dict[str, Any] | None = None
    """Dictionary add an offset to the magnetization direction of the magnets (key=magnet_X, value=angle[rad])"""
    Alpha0: float = Field(default=0, ge=0, le=6.29, json_schema_extra={"unit": "rad"})
    """Shift angle of the holes around circumference"""

    _package: ClassVar[str] = "Slot"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Slot.Hole.comp_height
    def comp_height(self, lam: Lamination | None = None) -> float:
        """Compute the height of the Hole (Rmax-Rmin)

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)

        Returns
        -------
        H : float
            Height of the hole

        """

        (Rmin, Rmax) = self.comp_radius(lam=lam)
        return Rmax - Rmin

    # Inlined from Methods.Slot.Hole.comp_magnetization_dict
    def comp_magnetization_dict(
        self, is_north=True, lam: Lamination | None = None
    ) -> dict:
        """Compute the dictionary of the magnetization direction of the magnets (key=magnet_X, value=angle[rad])
        Mangetization angle with Hole centered on Ox axis

        Parameters
        ----------
        self : Hole
            a Hole object
        is_north: True
            True: comp north magnetization, else add pi [rad]
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)

        Returns
        -------
        mag_dict: dict
            magnetization dictionary (key=magnet_X, value=angle[rad])
        """

        if self.magnetization_dict_offset is not None:
            mag_dict = self.magnetization_dict_offset.copy()
            if not is_north:
                for key in mag_dict.keys():
                    mag_dict[key] += np.pi
            return mag_dict
        else:
            return {}

    # Inlined from Methods.Slot.Hole.comp_radius
    def comp_radius(self, lam: Lamination | None = None):
        """Compute the radius of the min and max circle that contains the hole

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)

        Returns
        -------
        (Rmin,Rmax): tuple
            Radius of the circle that contains the hole

        """

        surf_list = self.build_geometry(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )
        point_list = []
        for surf in surf_list:
            for curve in surf.get_lines():
                point_list.extend(curve.discretize())

        abs_list = [np.abs(point) for point in point_list]
        Rmax = max(abs_list)
        Rmin = min(abs_list)
        return (Rmin, Rmax)

    # Inlined from Methods.Slot.Hole.comp_surface
    def comp_surface(self, lam: Lamination | None = None) -> float:
        """Compute the Hole total surface (by numerical computation).

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)

        Returns
        -------
        S : float
            Slot total surface [m**2]

        """

        surf_list = self.build_geometry(
            lam=lam, lam_label=None if lam is None else lam.get_label(is_add_id=False)
        )
        S = 0
        for surf in surf_list:
            S += surf.comp_surface()

        return S

    # Inlined from Methods.Slot.Hole.convert_to_UD
    def convert_to_UD(
        self, lam: Lamination | None = None, lam_label: str | None = None
    ):
        """Convert the hole to HoleUD

        Parameters
        ----------
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)
        """
        # Local import: avoids circular imports
        from pyleecan.Classes_pydantic.slot.hole_ud import HoleUD

        surf_list = self.build_geometry(lam=lam, lam_label=lam_label)
        magnet_dict = self.get_magnet_dict()
        magnetization_dict = self.comp_magnetization_dict(lam=lam)

        return HoleUD(
            surf_list=surf_list,
            magnet_dict=magnet_dict,
            Zh=self.Zh,
            mat_void=self.mat_void,
            magnetization_dict_offset=magnetization_dict,
        )

    # Inlined from Methods.Slot.Hole.get_is_stator
    def get_is_stator(self, lam: Lamination | None = None) -> bool:
        """Return True if the parent lamination is stator and False if is a rotor

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination
            Lamination of the hole (default: the parent of the hole)

        Returns
        -------
        is_stator: bool
            True if the Lamination is a stator and False if not
        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            return lam.is_stator
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")

    # Inlined from Methods.Slot.Hole.get_magnet_by_id
    def get_magnet_by_id(self, index: int) -> Magnet:
        """Return the magnet at the corresponding index
        returns None is the magnet is None
        Raise error if the hole doesn't have a magnet for the corresponding index

        Parameters
        ----------
        self : Hole
            A Hole object
        index : int
            Index of the magnet to return
        Returns
        -------
        magnet : Magnet
            Magnet object (or None)
        """

        label = "magnet_" + str(index)
        if hasattr(self, label):
            return getattr(self, label)
        elif hasattr(self, "magnet_dict") and label in self.magnet_dict:
            return self.magnet_dict[label]
        else:
            raise MagnetIndexError(
                "Hole of type " + str(type(self)) + " has no magnet " + label
            )

    # Inlined from Methods.Slot.Hole.get_magnet_dict
    def get_magnet_dict(self) -> dict[str, Magnet]:
        """Return a dictionary with all the magnets of the Hole

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        magnet_dict : {Magnet}
            Dictionary of magnet (key = magnet_X, value= Magnet or None)
        """

        if hasattr(self, "magnet_dict"):
            return self.magnet_dict
        else:
            ii = 0
            magnet_dict = {}
            while hasattr(self, "magnet_" + str(ii)):
                magnet_dict["magnet_" + str(ii)] = getattr(self, "magnet_" + str(ii))
                ii += 1
            return magnet_dict

    # Inlined from Methods.Slot.Hole.get_R_id
    def get_R_id(self, lam: Lamination | None = None) -> tuple[int, str]:
        """Return the "Radial" index for label (index in lam.hole or lam.axial_vent)

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination
            Lamination of the hole (default: the parent of the hole)

        Returns
        -------
        R_id : int
            "Radial" index of the hole in the lamination
        surf_type : str
            Label to use for the surface type (HoleV or Vent)
        """
        lam = container_or_parent(self, lam, "lam")

        if lam is None:  # Compatibility For plotting
            return (0, HOLEV_LAB)
        elif hasattr(lam, "get_hole_list") and self in lam.get_hole_list():
            return (lam.get_hole_list().index(self), HOLEV_LAB)
        elif lam.axial_vent is not None and self in lam.axial_vent:
            return (lam.axial_vent.index(self), VENT_LAB)
        else:
            raise Exception("Error, impossible to get Hole R-id")

    # Inlined from Methods.Slot.Hole.get_Rbo
    def get_Rbo(self, lam: Lamination | None = None) -> float:
        """Return the parent lamination bore radius

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination
            Lamination of the hole (default: the parent of the hole)

        Returns
        -------
        Rbo: float
            The parent lamination bore radius [m]

        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            return lam.get_Rbo()
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")

    # Inlined from Methods.Slot.Hole.get_Rext
    def get_Rext(self, lam: Lamination | None = None) -> float:
        """Return the parent lamination exterior radius

        Parameters
        ----------
        self : Hole
            A Hole object
        lam : Lamination
            Lamination of the hole (default: the parent of the hole)

        Returns
        -------
        Rext: float
            The parent lamination exterior radius [m]

        """
        lam = container_or_parent(self, lam, "lam")

        if lam is not None:
            return lam.Rext
        else:
            raise ParentMissingError("Error: The hole is not inside a Lamination")

    # Inlined from Methods.Slot.Hole.has_magnet
    def has_magnet(self) -> bool:
        """Return if the Hole has magnets

        Parameters
        ----------
        self : Hole
            A Hole object

        Returns
        -------
        has_magnet : bool
            False

        """

        return False

    # Inlined from Methods.Slot.Hole.plot
    def plot(
        self,
        fig: Figure | None = None,
        ax: Axes | None = None,
        title: str | None = None,
        display_magnet: bool = True,
        is_add_arrow: bool = False,
        is_add_ref: bool = False,
        is_show_fig: bool = True,
        is_all_hole: bool = False,
        lam: Lamination | None = None,
        lam_label: str | None = None,
    ) -> tuple[Figure, Axes]:
        """Plot the Hole in a matplotlib fig

        Parameters
        ----------
        self : Hole
            A Hole object
        fig :
            if None, open a new fig and plot, else add to the current
            one (Default value = None)
        title: str
            Figure title
        display_magnet : bool
            if True, plot the magnet inside the hole, if there is any (Default value = True)
        is_add_arrow : bool
            To add an arrow for the magnetization
        is_add_ref : bool
            True to add the reference points of the surfaces
        is_all_hole : bool
            True to plot the Zh holes
        lam : Lamination, optional
            Lamination holding the hole (default: the parent)
        lam_label : str, optional
            Label of the lamination (default: lam.get_label(), which reads
            the machine holding the lamination)

        Returns
        -------
        fig : Matplotlib.figure.Figure
            Figure containing the plot
        ax : Matplotlib.axes.Axes object
            Axis containing the plot
        """

        display = fig is None
        if display:
            color = "k"
        else:
            color = "w"

        surf_hole = self.build_geometry(lam=lam, lam_label=lam_label)
        if is_all_hole:
            # Duplicate the hole surfaces
            surf_hole = self.transform_hole_surf(
                hole_surf_list=surf_hole, Zh=self.Zh, sym=1, alpha=0, delta=0
            )

        patches = []
        for surf in surf_hole:
            label_dict = decode_label(surf.label)
            if HOLEM_LAB in label_dict["surf_type"] and display_magnet:
                patches.extend(surf.get_patches(color=self.MAGNET_COLOR))
            else:
                patches.extend(surf.get_patches(color=color))

        # Display the result
        (fig, ax, patch_leg, label_leg) = init_fig(fig, ax)
        ax.set_xlabel("(m)")
        ax.set_ylabel("(m)")
        if title is None:
            ax.set_title("Hole")
        else:
            ax.set_title(title)
        # Add all the hole (and magnet) to fig
        for patch in patches:
            ax.add_patch(patch)

        # Magnetization
        if is_add_arrow:
            H = self.comp_height(lam=lam)
            mag_dict = self.comp_magnetization_dict(lam=lam)
            for magnet_name, mag_dir in mag_dict.items():
                # Get the correct surface
                mag_surf = None
                mag_id = int(magnet_name.split("_")[-1])
                for surf in surf_hole:
                    label_dict = decode_label(surf.label)
                    if (
                        HOLEM_LAB in label_dict["surf_type"]
                        and label_dict["T_id"] == mag_id
                    ):
                        mag_surf = surf
                        break
                if mag_surf is None:
                    raise ValueError(
                        f"{type(self).__name__}.plot: no surface of {magnet_name} "
                        "in the geometry of the hole"
                    )
                # Create arrow coordinates
                Z1 = mag_surf.point_ref
                Z2 = mag_surf.point_ref + H / 5 * np.exp(1j * mag_dir)
                ax.annotate(
                    text="",
                    xy=(Z2.real, Z2.imag),
                    xytext=(Z1.real, Z1.imag),
                    arrowprops=dict(
                        arrowstyle="->", linewidth=1, color=self.ARROW_COLOR
                    ),
                )

        # Add reference point
        if is_add_ref:
            for surf in self.surf_list:
                ax.plot(surf.point_ref.real, surf.point_ref.imag, "rx")

        # Axis Setup
        ax.axis("equal")
        try:
            Lim = self.get_Rbo(lam=lam) * 1.2
            ax.set_xlim(-Lim, Lim)
            ax.set_ylim(-Lim, Lim)
        except ParentMissingError:
            pass

        if display_magnet and HOLEM_LAB in [surf.label for surf in surf_hole]:
            patch_leg.append(Patch(color=self.MAGNET_COLOR))
            label_leg.append("Magnet")
            ax.legend(patch_leg, label_leg)
        if is_show_fig:
            fig.show()
        return fig, ax

    # Inlined from Methods.Slot.Hole.set_magnet_by_id
    def set_magnet_by_id(self, index: int, magnet: Magnet) -> None:
        """Set the magnet at the corresponding index
        Raise error if the hole doesn't have a magnet for the corresponding index

        Parameters
        ----------
        self : Hole
            A Hole object
        index : int
            Index of the magnet to return
        magnet : Magnet
            Magnet object to set (or None)
        """

        label = "magnet_" + str(index)
        if hasattr(self, label):
            setattr(self, label, magnet)
        elif hasattr(self, "magnet_dict") and label in self.magnet_dict:
            self.magnet_dict[label] = magnet
        else:
            raise MagnetIndexError(
                "Hole of type " + str(type(self)) + " has no magnet " + label
            )

    # Inlined from Methods.Slot.Hole.transform_hole_surf
    @staticmethod
    def transform_hole_surf(
        hole_surf_list,
        Zh,
        sym: int,
        alpha: float,
        delta: complex,
        is_split: bool = False,
        BC_prop_right: str | None = None,
        BC_prop_left: str | None = None,
    ) -> list:
        """Take a list of surface for a single hole and apply the
        transformation (rotate, translate, duplicate)

        Parameters
        ----------
        surf_list : list
            List of the surface to edit (single hole)
        sym : int
            Symetry to apply 2 = half the machine (Default value = 1 => full machine)
        alpha : float
            Angle for rotation (Default value = 0) [rad]
        delta : complex
            Complex for translation (Default value = 0)
        is_stator : bool
            True if ventilation is on the stator and 0 on the rotor (Default value = True)
        is_split : bool
            When sym>1, call surf.split_line to cut the surfaces
        BC_prop_right : str
            BOUNDARY_PROP_LAB to set on right cut
        BC_prop_left : str
            BOUNDARY_PROP_LAB to set on left cut

        Returns
        -------
        surf_list: list
            A list of transformed surface
        """

        assert Zh % sym == 0

        # Default BC
        lam_label = decode_label(hole_surf_list[0].label)["lam_label"]
        if BC_prop_right is None:
            BC_prop_right = lam_label + "_" + YSR_LAB
        if BC_prop_left is None:
            BC_prop_left = lam_label + "_" + YSL_LAB

        # Rotate/translate
        if alpha != 0 or delta != 0:
            for surf in hole_surf_list:
                surf.rotate(alpha)
                surf.translate(delta)

        # Duplicate to have Zh/sym all the hole surfaces
        surf_list = []
        for ii in range(Zh // sym):
            for surf in hole_surf_list:
                new_surf = surf.copy()
                new_surf.rotate(ii * 2 * np.pi / Zh)
                # Update label like "Rotor-0_HoleVoid_R0-T0-S0"
                new_surf.label = update_RTS_index(label=new_surf.label, S_id=ii)
                surf_list.append(new_surf)

        # Split the surfaces for symmetry
        if is_split and sym > 1:
            # Add an extra surface for each cut (alpha0 > 0)
            for surf in hole_surf_list:
                last_surf = surf.copy()
                last_surf.rotate((ii + 1) * 2 * np.pi / Zh)
                # Update label like "Rotor-0_HoleVoid_R0-T0-S0"
                last_surf.label = update_RTS_index(label=last_surf.label, S_id=ii + 1)
                surf_list.append(last_surf)

                first_surf = surf.copy()
                first_surf.rotate((Zh - 1) * 2 * np.pi / Zh)
                # Update label like "Rotor-0_HoleVoid_R0-T0-S0"
                first_surf.label = update_RTS_index(label=first_surf.label, S_id=Zh - 1)
                surf_list.append(first_surf)

            cut_list = []
            for surf in surf_list:
                # Cut Ox axis
                top, _ = surf.split_line(
                    0,
                    100,
                    is_join=True,
                    prop_dict_join={BOUNDARY_PROP_LAB: BC_prop_right},
                )
                if top is not None and sym > 2:
                    # Cut O-"sym angle" axis
                    _, bot = top.split_line(
                        0,
                        100 * np.exp(1j * 2 * np.pi / sym),
                        is_join=True,
                        prop_dict_join={BOUNDARY_PROP_LAB: BC_prop_left},
                    )
                    if bot is not None:
                        cut_list.append(bot)
                elif top is not None:  # Half the machine => Only one cut required
                    cut_list.append(top)
            surf_list = cut_list

        return surf_list
