# v2
# Experimental pydantic model generated from Generator/ClassesRef/Machine/FrameBar.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from copy import deepcopy
from typing import TYPE_CHECKING, ClassVar

import numpy as np
from pydantic import Field

from pyleecan.classes_common.parents import container_or_parent
from pyleecan.Classes_pydantic.geometry.arc1 import Arc1
from pyleecan.Classes_pydantic.geometry.arc2 import Arc2
from pyleecan.Classes_pydantic.geometry.segment import Segment
from pyleecan.Classes_pydantic.geometry.surf_line import SurfLine
from pyleecan.Classes_pydantic.machine.frame import Frame

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.geometry.line import Line
    from pyleecan.Classes_pydantic.machine.machine import Machine


class FrameBar(Frame):
    """machine frame with polar structural bars between frame and outer lamination

    Attributes
    ----------
    Nbar : int
        Number of bars
        Unit: m; Default: 8; Minimum: 1
    wbar : float
        Width of bars
        Unit: m; Default: 0.01; Minimum: 0
    """

    Nbar: int = Field(default=8, ge=1, json_schema_extra={"unit": "m"})
    """Number of bars"""
    wbar: float = Field(default=0.01, ge=0, json_schema_extra={"unit": "m"})
    """Width of bars"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Machine.FrameBar.build_geometry
    def build_geometry(
        self,
        sym: int = 1,
        alpha: float = 0,
        delta: complex = 0,
        machine: Machine | None = None,
    ) -> list:
        """Build the geometry of the Frame with structural Bars

        Parameters
        ----------
        self : FrameBar
            FrameBar Object
        sym : int
            symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        machine : Machine, optional
            Machine holding the frame (used by FrameBar: the outer lamination)

        Returns
        -------
        surf_list : list
            list of surface

        """

        # Build Frame Geometry
        surf_list_frame = Frame.build_geometry(self, sym, alpha, delta)
        # Build Bar Geometry
        surf_list_bar = self.build_geometry_bar(sym, alpha, delta, machine=machine)

        surf_list = surf_list_frame + surf_list_bar
        return surf_list

    # Inlined from Methods.Machine.FrameBar.build_geometry_bar
    def build_geometry_bar(
        self,
        sym: int = 1,
        alpha: float = 0,
        delta: complex = 0,
        machine: Machine | None = None,
    ) -> list:
        """Build the geometry of the structural bars

        Parameters
        ----------
        self : FrameBar
            FrameBar Object
        sym : int
            symmetry factor (1= full machine, 2= half of the machine...)
        alpha : float
            Angle for rotation [rad]
        delta : complex
            Complex value for translation
        machine : Machine, optional
            Machine holding the frame (default: the parent)

        Returns
        -------
        surf_list : list
            list of surface

        """
        machine = container_or_parent(self, machine, "machine")
        surf_list = []
        h_gap = self.comp_height_gap(machine=machine)
        if h_gap > 0:
            lam_outer = machine.get_lam_list()[-1]
            ###Rectangular Shape
            # #Define Points
            # Z0 = lam_outer.Rext
            # Z1 = Z0 + self.wbar * 1j / 2.0
            # Z2 = Z1 + h_gap
            # Z3 = Z2 - self.wbar * 1j
            # Z4 = Z0 - self.wbar * 1j / 2.0
            # #Define Lines
            # curve_list = list()
            # curve_list.append(Segment(Z1, Z2))
            # curve_list.append(Segment(Z2, Z3))
            # curve_list.append(Segment(Z3, Z4))
            # curve_list.append(Segment(Z4, Z1))

            ###Circular Shape
            # Define Points
            Z0 = lam_outer.Rext
            rot_angle = np.arcsin(self.wbar / 2.0 / Z0)
            Z1 = Z0 * np.exp(rot_angle * -1j)
            Z2 = (Z0 + h_gap) * np.exp(rot_angle * -1j)
            Z3 = (Z0 + h_gap) * np.exp(rot_angle * 1j)
            Z4 = Z0 * np.exp(rot_angle * 1j)
            # Define Lines
            curve_list: list[Line] = []
            curve_list.append(Segment(begin=Z1, end=Z2))
            curve_list.append(Arc1(begin=Z2, end=Z3, radius=self.Rint))
            curve_list.append(Segment(begin=Z3, end=Z4))
            curve_list.append(Arc2(begin=Z4, center=0, angle=-rot_angle))
            # Define Surface
            surf_bar = SurfLine(
                line_list=curve_list,
                label="Bar",
                point_ref=self.Rext - h_gap / 2,
            )
            # Rotate surface so bars are evenly distributed
            surf_list.append(deepcopy(surf_bar))
            bar_angle = 2 * np.pi / self.Nbar
            for i in range(1, self.Nbar):
                surf_bar.rotate(bar_angle)
                surf_list.append(deepcopy(surf_bar))

        # Apply the transformations
        for surf in surf_list:
            surf.rotate(alpha)
            surf.translate(delta)

        return surf_list

    # Inlined from Methods.Machine.FrameBar.comp_height_gap
    def comp_height_gap(self, machine: Machine | None = None) -> float:
        """Computation of the Height of the gap between the Frame and Outer Lamination

        Parameters
        ----------
        self : FrameBar
            A FrameBar object
        machine : Machine, optional
            Machine holding the frame (default: the parent)

        Returns
        -------
        Hgap: float
            Height of the Gap [m]

        """
        machine = container_or_parent(self, machine, "machine")
        lam_outer = machine.get_lam_list()[-1]

        return self.Rint - lam_outer.Rext

    # Inlined from Methods.Machine.FrameBar.comp_surface
    def comp_surface(self, machine: Machine | None = None) -> float:
        """Compute the surface of the Frame including the structural bars

        Parameters
        ----------
        self : FrameBar
            A FrameBar object
        machine : Machine, optional
            Machine holding the frame (used by FrameBar: the outer lamination)

        Returns
        -------
        Sfra: float
            Surface of the Frame [m**2]

        """

        # Outer Frame Surface
        S_ext = (self.Rext**2) * np.pi
        S_int = (self.Rint**2) * np.pi
        S_outer = S_ext - S_int

        # Bar Surface
        S_bar = self.comp_surface_bar(machine=machine)

        return S_outer + S_bar

    # Inlined from Methods.Machine.FrameBar.comp_surface_bar
    def comp_surface_bar(self, machine: Machine | None = None) -> float:
        """Compute the surface of the structural Bars

        Parameters
        ----------
        self : FrameBar
            A FrameBar object
        machine : Machine, optional
            Machine holding the frame (used by FrameBar: the outer lamination)

        Returns
        -------
        Sbar: float
            Surface of the structural Bars [m**2]

        """
        # #Calculation for rectangular shape
        # n_bar = self._get_Nbar()
        # w_bar = self._get_wbar()
        # h_gap = self.comp_height_gap()
        # Sbar = n_bar * w_bar * h_gap

        # Calculation for circular shape
        r_out = self.Rint  # Legacy: the property getter _get_Rint()
        h_gap = self.comp_height_gap(machine=machine)
        r_in = r_out - h_gap
        rot_angle = 2 * np.arcsin(self.wbar / 2.0 / r_in)
        Sbar = self.Nbar * np.pi * (r_out**2 - r_in**2) * rot_angle / (2 * np.pi)

        return Sbar

    # Inlined from Methods.Machine.FrameBar.comp_surface_gap
    def comp_surface_gap(self, machine: Machine | None = None) -> float:
        """Compute the surface of the Gap between the Frame and outer Lamination

        Parameters
        ----------
        self : FrameBar
            A FrameBar object
        machine : Machine, optional
            Machine holding the frame (used by FrameBar: the outer lamination)

        Returns
        -------
        Sgap: float
            Surface of the Gap [m**2]

        """

        # Surface of the external disk
        S_ext = (self.Rext**2) * np.pi
        # Surface of the internal disk
        S_int = (self.Rint**2) * np.pi
        # Surface of the bars
        S_bar = self.comp_surface_bar(machine=machine)

        Sgap = S_ext - S_int - S_bar

        return Sgap
