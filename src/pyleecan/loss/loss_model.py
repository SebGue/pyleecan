from __future__ import annotations

from typing import Any, TYPE_CHECKING

from pyleecan._core.pyleecan_model import PyleecanModel


class LossModel(PyleecanModel):
    """Abstract Loss Model Class

    Attributes
    ----------
    name : str
        Name of the loss simulation (has to be unique)
        Default: ""
    group : str
        Group in which the loss will be computed
        Default: ""
    coeff_dict : dict or None
        dict of coefficients to compute losses with respect to frequency
        Default: None
    """

    name: str = ""
    """Name of the loss simulation (has to be unique)"""
    group: str = ""
    """Group in which the loss will be computed"""
    coeff_dict: dict[str, Any] | None = None
    """dict of coefficients to compute losses with respect to frequency"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def comp_loss(self, *args: Any, **kwargs: Any) -> Any: ...

        def comp_loss_time(self, *args: Any, **kwargs: Any) -> Any: ...

        def comp_loss_freq(self, *args: Any, **kwargs: Any) -> Any: ...
