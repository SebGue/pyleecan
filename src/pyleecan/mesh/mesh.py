from __future__ import annotations

from typing import TYPE_CHECKING, Any, Optional

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Mesh(PyleecanModel):
    """Abstract Class for mesh related classes.

    Attributes
    ----------
    dimension : int, default 2, minimum 1, maximum 3
        Dimension of the physical problem
    """

    dimension: int = Field(default=2, ge=1, le=3)

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        node: Any = Field(init=False)
        sym: Any = Field(init=False)
        is_antiper_a: Any = Field(init=False)
        element_dict: Any = Field(init=False)

        def get_mesh_pv(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_element(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_normals(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_element_area(self, *args: Any, **kwargs: Any) -> Any: ...

        def renum(self, *args: Any, **kwargs: Any) -> None: ...

        def perm_coord(self, *args: Any, **kwargs: Any) -> Any: ...

        def convert(self, *args: Any, **kwargs: Any) -> Any: ...

    def get_node_coordinate(
        self, indices: Optional[np.typing.ArrayLike] = None
    ) -> np.ndarray:
        """Return the coordinates of the node with provided indices.
        If indices is not specified, returns every node coordinates.

        Parameters
        ----------
        indices : Optional[ArrayLike], optional
            Indices of the targeted nodes. If None, return all.

        Returns
        -------
        np.ndarray
            nodes coordinates
        """

        raise NotImplementedError("Mesh is an abstract class")
