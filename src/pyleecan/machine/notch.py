from __future__ import annotations

from typing import TYPE_CHECKING, Any

from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.material.material import Material

if TYPE_CHECKING:
    pass


class Notch(PyleecanModel):
    """Notches of a lamination (abstract).

    Attributes
    ----------
    key_mat : Material or None, default None
        The material of the key (if None, no key to add)
    """

    key_mat: Material | None = None

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method; the attributes with init=False,
        # so that a checker does not take them for parameters of the constructor)

        notch_shape: Any = Field(init=False)
        alpha: Any = Field(init=False)

        def get_key_Ox_radius(self, *args: Any, **kwargs: Any) -> float | None: ...

        def build_geometry_key(self, *args: Any, **kwargs: Any) -> list[Any]: ...

        def get_notch_desc_list(self, *args: Any, **kwargs: Any) -> list[dict]: ...

        def comp_periodicity_spatial(
            self, *args: Any, **kwargs: Any
        ) -> tuple[int, bool]: ...

        def comp_surface(self, *args: Any, **kwargs: Any) -> float: ...

    def has_key(self) -> bool:
        """Check if a there is key in the notch.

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
