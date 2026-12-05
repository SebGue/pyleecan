"""Abstract class for normalizations."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
from pyleecan._core.pyleecan_model import PyleecanModel


class Normalization(PyleecanModel):
    """Abstract class for normalizations

    Attributes
    ----------
    unit : str
        Normalization must be applied on axis values in this unit
        Default: "SI"
    """

    unit: str = "SI"
    """Normalization must be applied on axis values in this unit"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def normalize(self, *args: Any, **kwargs: Any) -> Any: ...

        @property
        def ref(self) -> Any: ...
        @ref.setter
        def ref(self, value: Any) -> None: ...

        @property
        def vector(self) -> Any: ...
        @vector.setter
        def vector(self, value: Any) -> None: ...
