from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Normalization(PyleecanModel):
    """Abstract class for normalizations.

    Attributes
    ----------
    unit : str, default "SI"
        Normalization must be applied on axis values in this unit
    """

    unit: str = "SI"

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        def normalize(self, *args: Any, **kwargs: Any) -> Any: ...

        ref: Any = Field(init=False)
        vector: Any = Field(init=False)
