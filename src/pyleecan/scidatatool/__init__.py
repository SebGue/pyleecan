"""Generated classes of the scidatatool sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.scidatatool import Data``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.scidatatool.data import Data as Data
    from pyleecan.Classes_pydantic.scidatatool.data_1d import Data1D as Data1D
    from pyleecan.Classes_pydantic.scidatatool.data_dual import DataDual as DataDual
    from pyleecan.Classes_pydantic.scidatatool.data_freq import DataFreq as DataFreq
    from pyleecan.Classes_pydantic.scidatatool.data_linspace import DataLinspace as DataLinspace
    from pyleecan.Classes_pydantic.scidatatool.data_nd import DataND as DataND
    from pyleecan.Classes_pydantic.scidatatool.data_pattern import DataPattern as DataPattern
    from pyleecan.Classes_pydantic.scidatatool.data_time import DataTime as DataTime
    from pyleecan.Classes_pydantic.scidatatool.norm_affine import NormAffine as NormAffine
    from pyleecan.Classes_pydantic.scidatatool.norm_func import NormFunc as NormFunc
    from pyleecan.Classes_pydantic.scidatatool.norm_indices import NormIndices as NormIndices
    from pyleecan.Classes_pydantic.scidatatool.norm_ref import NormRef as NormRef
    from pyleecan.Classes_pydantic.scidatatool.norm_vector import NormVector as NormVector
    from pyleecan.Classes_pydantic.scidatatool.normalization import Normalization as Normalization
    from pyleecan.Classes_pydantic.scidatatool.requested_axis import RequestedAxis as RequestedAxis
    from pyleecan.Classes_pydantic.scidatatool.vector_field import VectorField as VectorField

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
