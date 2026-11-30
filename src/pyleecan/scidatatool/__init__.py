"""Generated classes of the scidatatool sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.scidatatool import Data``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.scidatatool.data import Data
    from pyleecan.scidatatool.data_1d import Data1D
    from pyleecan.scidatatool.data_dual import DataDual
    from pyleecan.scidatatool.data_freq import DataFreq
    from pyleecan.scidatatool.data_linspace import DataLinspace
    from pyleecan.scidatatool.data_nd import DataND
    from pyleecan.scidatatool.data_pattern import DataPattern
    from pyleecan.scidatatool.data_time import DataTime
    from pyleecan.scidatatool.norm_affine import NormAffine
    from pyleecan.scidatatool.norm_func import NormFunc
    from pyleecan.scidatatool.norm_indices import NormIndices
    from pyleecan.scidatatool.norm_ref import NormRef
    from pyleecan.scidatatool.norm_vector import NormVector
    from pyleecan.scidatatool.normalization import Normalization
    from pyleecan.scidatatool.requested_axis import RequestedAxis
    from pyleecan.scidatatool.vector_field import VectorField

__all__ = [
    "Data",
    "Data1D",
    "DataDual",
    "DataFreq",
    "DataLinspace",
    "DataND",
    "DataPattern",
    "DataTime",
    "NormAffine",
    "NormFunc",
    "NormIndices",
    "NormRef",
    "NormVector",
    "Normalization",
    "RequestedAxis",
    "VectorField",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Data": "data",
        "Data1D": "data_1d",
        "DataDual": "data_dual",
        "DataFreq": "data_freq",
        "DataLinspace": "data_linspace",
        "DataND": "data_nd",
        "DataPattern": "data_pattern",
        "DataTime": "data_time",
        "NormAffine": "norm_affine",
        "NormFunc": "norm_func",
        "NormIndices": "norm_indices",
        "NormRef": "norm_ref",
        "NormVector": "norm_vector",
        "Normalization": "normalization",
        "RequestedAxis": "requested_axis",
        "VectorField": "vector_field",
    },
)
