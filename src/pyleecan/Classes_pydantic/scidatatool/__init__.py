"""Generated classes of the scidatatool sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.scidatatool import Data``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .data import Data as Data
    from .data_1d import Data1D as Data1D
    from .data_dual import DataDual as DataDual
    from .data_freq import DataFreq as DataFreq
    from .data_linspace import DataLinspace as DataLinspace
    from .data_nd import DataND as DataND
    from .data_pattern import DataPattern as DataPattern
    from .data_time import DataTime as DataTime
    from .norm_affine import NormAffine as NormAffine
    from .norm_func import NormFunc as NormFunc
    from .norm_indices import NormIndices as NormIndices
    from .norm_ref import NormRef as NormRef
    from .norm_vector import NormVector as NormVector
    from .normalization import Normalization as Normalization
    from .requested_axis import RequestedAxis as RequestedAxis
    from .vector_field import VectorField as VectorField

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
