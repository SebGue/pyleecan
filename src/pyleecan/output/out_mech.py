"""Gather the outputs of the mechanical model."""

from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.scidatatool.data import Data


class OutMech(PyleecanModel):
    """Gather the outputs of the mechanical model.

    Attributes
    ----------
    axes_dict : {Data} or None, default None
        Dict containing axes data used for the mechanical model
    logger_name : str, default "Pyleecan.Mechanics"
        Name of the logger to use
    meshsolution : MeshSolution or None, default MeshSolution()
        FEA software mesh and solution
    FEA_dict : dict or None, default None
        Dictionary containing the main FEA parameter
    """

    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data used for the mechanical model"""
    logger_name: str = "Pyleecan.Mechanics"
    """Name of the logger to use"""
    meshsolution: MeshSolution | None = Field(default_factory=lambda: MeshSolution())
    """FEA software mesh and solution"""
    FEA_dict: dict[int | str, Any] | None = None
    """Dictionary containing the main FEA parameter"""
