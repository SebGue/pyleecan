"""Abstract class for solution related classes."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Solution(PyleecanModel):
    """Abstract class for solution related classes.

    Attributes
    ----------
    type_element : str
        Type of element (Point, Segment2, Triangle3, etc.)
        Default: "triangle"
    label : str
        Label to identify the solution
        Default: ""
    dimension : int
        Dimension of the physical problem
        Default: 2; Minimum: 1; Maximum: 3
    unit : str
        Unit of the solution
        Default: ""
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("label",)
    """Fields whose None (files of v1) is their default"""

    type_element: str = "triangle"
    """Type of element (Point, Segment2, Triangle3, etc.)"""
    label: str = ""
    """Label to identify the solution"""
    dimension: int = Field(default=2, ge=1, le=3)
    """Dimension of the physical problem"""
    unit: str = ""
    """Unit of the solution"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def field(self) -> Any: ...
        @field.setter
        def field(self, value: Any) -> None: ...

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def field(self) -> Any: ...
        @field.setter
        def field(self, value: Any) -> None: ...

        def get_axes_list(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_field(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_solution(self, *args: Any, **kwargs: Any) -> Any: ...
