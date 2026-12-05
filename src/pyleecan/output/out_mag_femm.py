from __future__ import annotations

from typing import Any, ClassVar

from pydantic import Field

from pyleecan.output.out_internal import OutInternal


class OutMagFEMM(OutInternal):
    """Class to store outputs related to MagFEMM magnetic model.

    Attributes
    ----------
    FEMM_dict : dict, default {}
        Dictionary containing the main FEMM parameters
    handler_list : list, default []
        List of FEMM Handler (more than 1 if nb_worker >1)
    """

    FEMM_dict: dict[str, Any] = Field(default_factory=dict)
    handler_list: list[Any] = Field(default_factory=list)

    _none_is_default: ClassVar[tuple[str, ...]] = ("FEMM_dict",)
    """Fields whose None (files of v1) is their default"""

    def clean(self, clean_level: int = 1) -> None:
        """Clean MagFEMM outputs depending on cleaning level.

        Parameters
        ----------
        self : OutMagFEMM
            the OutMagFEMM object to update
        clean_level : int
            Value to indicate which fields to clean in OutMagFEMM (default=1/min=0/max=4)

        """

        # if clean_level = 0:
        # keep all internal outputs

        if clean_level > 0:
            # clean FEMM_dict
            self.FEMM_dict = {}
