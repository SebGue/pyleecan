from __future__ import annotations

from typing import Any, ClassVar

from pydantic import Field

from pyleecan.output.out_internal import OutInternal


class OutMagElmer(OutInternal):
    """Class to store outputs related to MagElmer magnetic model.

    Attributes
    ----------
    FEA_dict : dict, default {}
        Dictionary containing the main FEA parameters
    """

    FEA_dict: dict[int | str, Any] = Field(default_factory=dict)

    _none_is_default: ClassVar[tuple[str, ...]] = ("FEA_dict",)
    """Fields whose None (files of v1) is their default"""

    def clean(self, clean_level: int = 1) -> None:
        """Clean MagElmer outputs depending on cleaning level.

        Parameters
        ----------
        self : OutMagElmer
            the OutMagElmer object to update
        clean_level : int
            Value to indicate which fields to clean in OutMagElmer (default=1/min=0/max=4)

        """

        # if clean_level = 0:
        # keep all internal outputs

        if clean_level > 0:
            # clean FEA_dict
            self.FEA_dict = {}
