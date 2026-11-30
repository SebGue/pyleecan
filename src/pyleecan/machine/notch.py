# Experimental pydantic model generated from Generator/ClassesRef/Machine/Notch.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

from pyleecan._core.legacy_model import LegacyModel
from pyleecan.material.material import Material

if TYPE_CHECKING:
    pass


class Notch(LegacyModel):
    """Notch

    Attributes
    ----------
    key_mat : Material or None
        The material of the key (if None, no key to add)
        Default: None
    """

    key_mat: Material | None = None
    """The material of the key (if None, no key to add)"""

    _package: ClassVar[str] = "Machine"
    """Name of the package of the legacy class module"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def get_key_Ox_radius(self, *args: Any, **kwargs: Any) -> float | None: ...

    # Inlined from Methods.Machine.Notch.has_key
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
