from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel


class Solution(PyleecanModel):
    """Abstract class for solution related classes.

    Attributes
    ----------
    type_element : str, default "triangle"
        Type of element (Point, Segment2, Triangle3, etc.)
    label : str, default ""
        Label to identify the solution
    dimension : int, default 2, minimum 1, maximum 3
        Dimension of the physical problem
    unit : str, default ""
        Unit of the solution
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("label",)
    """Fields whose None (files of v1) is their default"""

    type_element: str = "triangle"
    label: str = ""
    dimension: int = Field(default=2, ge=1, le=3)
    unit: str = ""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        field: Any = Field(init=False)

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        field: Any = Field(init=False)

        def get_axes_list(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_field(self, *args: Any, **kwargs: Any) -> Any: ...

        def get_solution(self, *args: Any, **kwargs: Any) -> Any: ...
