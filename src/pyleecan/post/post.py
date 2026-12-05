"""Abstract class for postprocessing."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan._core.pyleecan_model import PyleecanModel


class Post(PyleecanModel):
    """Abstract class for postprocessing

    Attributes
    ----------
    """

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def run(self) -> Any: ...
        @run.setter
        def run(self, value: Any) -> None: ...
