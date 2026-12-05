"""Abstract geometry class (A line between two points)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np

from pyleecan._core.pyleecan_model import PyleecanModel


class Line(PyleecanModel):
    """Abstract geometry class (A line between two points)

    Attributes
    ----------
    prop_dict : dict or None
        Property dictionary
        Default: None
    """

    LINE_NPOINT_D: ClassVar = 1
    """Default number of points added inside a line in discretize"""

    prop_dict: dict[str, Any] | None = None
    """Property dictionary"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def check(self, *args: Any, **kwargs: Any) -> None: ...

        def comp_length(self, *args: Any, **kwargs: Any) -> float: ...

        def discretize(self, *args: Any, **kwargs: Any) -> Any: ...

        def draw_FEMM(self, *args: Any, **kwargs: Any) -> None: ...

        def get_middle(self, *args: Any, **kwargs: Any) -> complex: ...

        def intersect_line(self, *args: Any, **kwargs: Any) -> list[complex]: ...

        def plot(self, *args: Any, **kwargs: Any) -> Any: ...

        def reverse(self, *args: Any, **kwargs: Any) -> None: ...

        def rotate(self, *args: Any, **kwargs: Any) -> None: ...

        def scale(self, *args: Any, **kwargs: Any) -> None: ...

        def translate(self, *args: Any, **kwargs: Any) -> None: ...

        def split_half(self, *args: Any, **kwargs: Any) -> None: ...

        def split_line(self, *args: Any, **kwargs: Any) -> Any: ...

        def is_on_line(self, *args: Any, **kwargs: Any) -> bool: ...

        def is_arc(self, *args: Any, **kwargs: Any) -> bool: ...

        def get_begin(self, *args: Any, **kwargs: Any) -> complex: ...

        def get_end(self, *args: Any, **kwargs: Any) -> complex: ...

        def get_center(self, *args: Any, **kwargs: Any) -> complex: ...

    def comp_normal(self) -> float:
        """Compute the normal direction of the Line
        Normal point is "on top" (begin=O and end on Ox)

        Parameters
        ----------
        self : Line
            a Line object

        Returns
        -------
        normal: float
            Angle of the vector between (Zbegin+Zend)/2 (even for arc) and the normal point [rad]
        """

        Zb = self.get_begin()
        Ze = self.get_end()
        Zm = (Zb + Ze) / 2  # "Middle" of the line
        L = self.comp_length() / 3

        # In ref begin=O and end on Ox
        Zm2 = (Zm - Zb) * np.exp(-1j * np.angle(Ze - Zb))
        Zn2 = Zm2 + 1j * L

        Zn = Zn2 * np.exp(1j * np.angle(Ze - Zb)) + Zb

        return np.angle(Zn - Zm)
