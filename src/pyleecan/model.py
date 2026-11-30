"""Names to write a class (``from pyleecan.model import NDArray``)."""

from pyleecan._core.legacy_model import LegacyModel as PyleecanModel
from pyleecan._core.pyleecan_model import Complex, NDArray

__all__ = ["Complex", "NDArray", "PyleecanModel"]
