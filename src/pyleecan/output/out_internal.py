"""Abstract class whose childs enable to store outputs related to a specific model."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan._core.pyleecan_model import PyleecanModel


class OutInternal(PyleecanModel):
    """Abstract class whose childs enable to store outputs related to a specific model

    Attributes
    ----------
    """

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def handler_list(self) -> list[Any]: ...
        @handler_list.setter
        def handler_list(self, value: list[Any]) -> None: ...

        @property
        def FEMM_dict(self) -> Any: ...
        @FEMM_dict.setter
        def FEMM_dict(self, value: Any) -> None: ...
