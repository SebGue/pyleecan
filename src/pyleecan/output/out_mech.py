from __future__ import annotations

from typing import Any, ClassVar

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
    meshsolution : MeshSolution or None, default None
        FEA software mesh and solution
    FEA_dict : dict, default {}
        Dictionary containing the main FEA parameter
    """

    axes_dict: dict[str, Data] | None = None
    logger_name: str = "Pyleecan.Mechanics"
    meshsolution: MeshSolution | None = None
    FEA_dict: dict[int | str, Any] = Field(default_factory=dict)

    _none_is_default: ClassVar[tuple[str, ...]] = ("FEA_dict",)
    """Fields whose None (files of v1) is their default"""
