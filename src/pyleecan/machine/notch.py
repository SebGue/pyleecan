"""Notches of a lamination (abstract)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.material.material import Material

if TYPE_CHECKING:
    pass


class Notch(PyleecanModel):
    """Notches of a lamination (abstract)

    Attributes
    ----------
    key_mat : Material or None
        The material of the key (if None, no key to add)
        Default: None
    """

    key_mat: Material | None = None
    """The material of the key (if None, no key to add)"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        @property
        def notch_shape(self) -> Any: ...
        @notch_shape.setter
        def notch_shape(self, value: Any) -> None: ...

        @property
        def alpha(self) -> Any: ...
        @alpha.setter
        def alpha(self, value: Any) -> None: ...

        def get_key_Ox_radius(self, *args: Any, **kwargs: Any) -> float | None: ...

        def build_geometry_key(self, *args: Any, **kwargs: Any) -> list[Any]: ...

        def get_notch_desc_list(self, *args: Any, **kwargs: Any) -> list[dict]: ...

        def comp_periodicity_spatial(
            self, *args: Any, **kwargs: Any
        ) -> tuple[int, bool]: ...

        def comp_surface(self, *args: Any, **kwargs: Any) -> float: ...

    def has_key(self) -> bool:
        """Check if a there is key in the notch

        Parameters
        ----------
        self : Notch
            A Notch object

        Returns
        -------
        has_key : bool
            True if the notch has a key
        """

        return self.key_mat is not None
