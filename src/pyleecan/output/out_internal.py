from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class OutInternal(PyleecanModel):
    """Abstract class whose childs enable to store outputs related to a specific model."""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        handler_list: list[Any] = Field(init=False)
        FEMM_dict: Any = Field(init=False)
