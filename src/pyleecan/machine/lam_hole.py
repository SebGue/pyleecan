# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/LamHole.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np
from pydantic import Field

from pyleecan.Classes_pydantic.machine.lam_h import LamH
from pyleecan.Classes_pydantic.machine.lamination import Lamination
from pyleecan.Classes_pydantic.slot.hole import Hole
from pyleecan.Functions_pydantic.utils.labels import HOLEM_LAB, decode_label

if TYPE_CHECKING:
    from matplotlib.axes import Axes

    from pyleecan.Classes_pydantic.machine.machine import Machine
    from pyleecan.Classes_pydantic.slot.hole import Hole


class LamHole(LamH):
    """Lamination with Hole with or without magnet or winding

    Attributes
    ----------
    hole : [Hole] or None
        lamination Hole
        Default: []
    """

    hole: list[Hole] = Field(default_factory=list)
    """lamination Hole"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.LamHole._plot_arrow_mag
    def _plot_arrow_mag(
        self,
        ax: Axes | None = None,
        sym: int = 1,
        alpha: float = 0,
        delta: complex = 0,
    ) -> None:
        """Plot the magnetization direction as arrow on top of the lamination
        (meant to be called by LamHole.plot)

        Parameters
        ----------
        self : LamHole
            A LamHole object
        ax : Matplotlib.axes.Axes object
            Axis on which to plot the arrow
        sym : int
            Symmetry factor (1= plot full machine, 2= half of the machine...)
        alpha : float
            angle for rotation (Default value = 0) [rad]
        delta : complex
            complex for translation (Default value = 0)
        """
        if ax is None:
            ax = plt.gca()

        for hole in self.hole:
            H = hole.comp_height(lam=self)
            mag_dict = hole.comp_magnetization_dict(lam=self)
            for magnet_name, mag_dir in mag_dict.items():
                # Get the correct surface
                mag_surf = None
                mag_id = int(magnet_name.split("_")[-1])
                mag = hole.get_magnet_by_id(mag_id)
                if mag is not None:
                    for surf in hole.build_geometry(
                        lam=self, lam_label=self.get_label(is_add_id=False)
                    ):
                        label_dict = decode_label(surf.label)
                        if (
                            HOLEM_LAB in label_dict["surf_type"]
                            and label_dict["T_id"] == mag_id
                        ):
                            mag_surf = surf
                            break
                    if mag_surf is None:
                        raise ValueError(
                            f"{type(self).__name__}: no surface of {magnet_name} in the "
                            "geometry of its hole"
                        )
                    # Create arrow coordinates
                    Zh = hole.Zh
                    for ii in range(int(Zh / sym)):
                        off = np.pi if ii % 2 == 1 else 0
                        if mag is not None and mag.type_magnetization == 3:
                            off -= np.pi / 2
                        Z1 = (mag_surf.point_ref + delta) * np.exp(
                            1j * (ii * 2 * np.pi / Zh + np.pi / Zh + alpha)
                        )
                        Z2 = (
                            mag_surf.point_ref
                            + delta
                            + H / 5 * np.exp(1j * (mag_dir + off))
                        ) * np.exp(1j * (ii * 2 * np.pi / Zh + np.pi / Zh + alpha))
                        ax.annotate(
                            text="",
                            xy=(Z2.real, Z2.imag),
                            xytext=(Z1.real, Z1.imag),
                            arrowprops=dict(arrowstyle="->", linewidth=1, color="b"),
                        )

    # Inlined from Methods.Machine.LamHole.build_geometry
    def build_geometry(
        self,
        sym: int = 1,
        alpha: float = 0,
        delta: complex = 0,
        is_circular_radius: bool = False,
        machine: Machine | None = None,
    ) -> list:
        """Build the geometry of the LamHole object

        Parameters
        ----------
        self : LamHole
            The LamHole to build in surface
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        is_circular_radius : bool
            True to add surfaces to "close" the Lamination radii
        machine : Machine, optional
            Machine holding the lamination (default: the parent)

        Returns
        -------
        surf_list : list
            list of surfaces needed to draw the lamination

        """

        # getting the Lamination surface

        surf_list = Lamination.build_geometry(
            self,
            sym=sym,
            alpha=alpha,
            delta=delta,
            is_circular_radius=is_circular_radius,
            machine=machine,
        )

        # Holes surface(s)
        for hole in self.hole:
            # Create the first hole surface(s)
            surf_hole = hole.build_geometry(
                alpha=np.pi / hole.Zh,
                lam=self,
                lam_label=self.get_label(machine=machine),
            )
            surf_list.extend(
                Hole.transform_hole_surf(
                    hole_surf_list=surf_hole, Zh=hole.Zh, sym=sym, alpha=0, delta=0
                )
            )

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list

    # Inlined from Methods.Machine.LamHole.get_hole_list
    def get_hole_list(self) -> list[Hole]:
        """Return the list of all the holes

        Parameters
        ----------
        self : LamHole
            A LamHole object

        Returns
        -------
        hole_list : [Hole]
            List of all the holes
        """
        if self.hole is None:
            self.hole = []
        return self.hole

    # Inlined from Methods.Machine.LamHole.get_magnet_number
    def get_magnet_number(self, sym: int = 1) -> int:
        """Return the number of magnet on the Lamination

        Parameters
        ----------
        self : LamHole
            A LamHole object
        sym : int
            Symmetry factor (1= full machine, 2= half of the machine...)

        Returns
        -------
        N_mag : int
            Number of magnets on the lamination
        """

        # Each hole can have several magnets
        nb_mag_per_hole = 0
        for hole in self.get_hole_list():
            nb_mag_per_hole += len(hole.get_magnet_dict())
        # There are Zs / sym holes of each set
        return int(self.get_Zs() / sym * nb_mag_per_hole)
