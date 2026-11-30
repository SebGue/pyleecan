from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from pydantic import Field

from pyleecan.mesh.solution_mat import SolutionMat

if TYPE_CHECKING:
    from pyleecan.mesh.mesh_solution import MeshSolution


class Mode(SolutionMat):
    """Structural module: Mode object

    Attributes
    ----------
    nat_freq : float or None
        Natural frequency of the mode
        Unit: Hz; Default: None
    order_circ : int or None
        Circumferential order
        Default: None; Minimum: 0
    order_long : int or None
        Longitudinal order
        Default: None; Minimum: 0
    """

    nat_freq: float | None = Field(default=None, json_schema_extra={"unit": "Hz"})
    """Natural frequency of the mode"""
    order_circ: int | None = Field(default=None, ge=0)
    """Circumferential order"""
    order_long: int | None = Field(default=None, ge=0)
    """Longitudinal order"""

    # Inlined from Methods.Simulation.Mode.get_shape_pol
    def get_shape_pol(self, meshsol: MeshSolution | None = None) -> np.ndarray:
        """Return the mode shape in cartesian coordinates.

        Parameters
        ----------
        self : Mode
            a Mode object
        meshsol : MeshSolution, optional
            Mesh solution holding the mode

        Returns
        -------
        shape : ndarray
            ndarray of the shape (Nnodes*Ndof)
        """
        raise NotImplementedError(
            "Mode.get_shape_pol is not written for the mesh of v2"
        )

    # Inlined from Methods.Simulation.Mode.get_shape_xyz
    def get_shape_xyz(self, meshsol: MeshSolution | None = None) -> np.ndarray:
        """Return the mode shape in cartesian coordinates.

        Parameters
        ----------
        self : Mode
            a Mode object
        meshsol : MeshSolution, optional
            Mesh solution holding the mode

        Returns
        -------
        shape : ndarray
            ndarray of the shape (Nnodes*Ndof)
        """
        raise NotImplementedError(
            "Mode.get_shape_xyz is not written for the mesh of v2"
        )

    # Inlined from Methods.Simulation.Mode.plot
    def plot(self, i: int, *, meshsol: MeshSolution) -> None:
        """Return the pyvista mesh object.

        Parameters
        ----------
        self : Mode
            a Mode object
        i : int
            index of the mode to plot
        meshsol : MeshSolution
            Mesh solution holding the mode

        Returns
        -------
        mesh : pyvista.core.pointset.StructuredGrid
            a pyvista StructuredGrid object
        """
        raise NotImplementedError("Mode.plot is not written for the mesh of v2")

    # Inlined from Methods.Simulation.Mode.plot_animated
    def plot_animated(self, i: int, *, meshsol: MeshSolution) -> None:
        """Return the pyvista mesh object.

        Parameters
        ----------
        self : Mode
            a Mode object
        i : int
            index of the mode to plot
        meshsol : MeshSolution
            Mesh solution holding the mode

        Returns
        -------
        mesh : pyvista.core.pointset.StructuredGrid
            a pyvista StructuredGrid object
        """
        raise NotImplementedError(
            "Mode.plot_animated is not written for the mesh of v2"
        )
