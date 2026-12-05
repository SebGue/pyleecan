"""Abstract class for Data Import/Generation."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan._core.pyleecan_model import PyleecanModel


class Import(PyleecanModel):
    """Abstract class for Data Import/Generation

    Attributes
    ----------
    """

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def get_data(self, *args: Any, **kwargs: Any) -> Any: ...
