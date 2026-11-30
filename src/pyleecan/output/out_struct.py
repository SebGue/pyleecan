# Experimental pydantic model generated from Generator/ClassesRef/Output/OutStruct.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import Any, ClassVar

from pydantic import Field

from pyleecan.Classes_pydantic._legacy_model import LegacyModel
from pyleecan.Classes_pydantic.mesh.mesh_solution import MeshSolution
from pyleecan.Classes_pydantic.scidatatool.data import Data


class OutStruct(LegacyModel):
    """Gather the structural module outputs

    Attributes
    ----------
    axes_dict : {Data} or None
        Dict containing axes data used for Structural
        Default: None
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Structural"
    meshsolution : MeshSolution or None
        FEA software mesh and solution
        Default: MeshSolution()
    FEA_dict : dict or None
        dictionary containing the main FEA parameter
        Default: None
    """

    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data used for Structural"""
    logger_name: str = "Pyleecan.Structural"
    """Name of the logger to use"""
    meshsolution: MeshSolution = Field(default_factory=lambda: MeshSolution())
    """FEA software mesh and solution"""
    FEA_dict: dict[str, Any] | None = None
    """dictionary containing the main FEA parameter"""

    _package: ClassVar[str] = "Output"
    """Name of the package of the legacy class module"""
