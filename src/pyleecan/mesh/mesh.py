from __future__ import annotations

from typing import TYPE_CHECKING, Any, Optional

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Mesh(PyleecanModel):
    """Abstract Class for mesh related classes

    Attributes
    ----------
    dimension : int
        Dimension of the physical problem
        Default: 2; Minimum: 1; Maximum: 3
    """

    dimension: int = Field(default=2, ge=1, le=3)
    """Dimension of the physical problem"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def get_element_area(self, *args: Any, **kwargs: Any) -> np.ndarray: ...

        @property
        def element_dict(self) -> dict[str, Any]: ...
        @element_dict.setter
        def element_dict(self, value: dict[str, Any]) -> None: ...

    # Inlined from Methods.Mesh.Mesh.get_node_coordinate
    def get_node_coordinate(
        self, indices: Optional[np.typing.ArrayLike] = None
    ) -> np.ndarray:
        """Return the coordinates of the node with provided indices.
        If indices is not specified, returns every node coordinates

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
