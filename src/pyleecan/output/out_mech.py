"""Gather the outputs of the mechanical model."""

from __future__ import annotations

from typing import Any

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.scidatatool.data import Data


class OutMech(PyleecanModel):
    """Gather the outputs of the mechanical model

    Attributes
    ----------
    axes_dict : {Data} or None
        Dict containing axes data used for the mechanical model
        Default: None
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Mechanics"
    meshsolution : MeshSolution or None
        FEA software mesh and solution
        Default: MeshSolution()
    FEA_dict : dict or None
        dictionary containing the main FEA parameter
        Default: None
    """

    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data used for the mechanical model"""
    logger_name: str = "Pyleecan.Mechanics"
    """Name of the logger to use"""
    meshsolution: MeshSolution | None = Field(default_factory=lambda: MeshSolution())
    """FEA software mesh and solution"""
    FEA_dict: dict[int | str, Any] | None = None
    """dictionary containing the main FEA parameter"""
