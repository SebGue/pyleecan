"""Generated classes of the material sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.material import MatEconomical``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.material.mat_economical import MatEconomical
    from pyleecan.material.mat_electrical import MatElectrical
    from pyleecan.material.mat_ht import MatHT
    from pyleecan.material.mat_magnetics import MatMagnetics
    from pyleecan.material.mat_structural import MatStructural
    from pyleecan.material.material import Material
    from pyleecan.material.model_bh import ModelBH
    from pyleecan.material.model_bh_arctangent import ModelBH_arctangent
    from pyleecan.material.model_bh_exponential import ModelBH_exponential
    from pyleecan.material.model_bh_langevin import ModelBH_Langevin
    from pyleecan.material.model_bh_linear_sat import ModelBH_linear_sat

__all__ = [
    "MatEconomical",
    "MatElectrical",
    "MatHT",
    "MatMagnetics",
    "MatStructural",
    "Material",
    "ModelBH",
    "ModelBH_Langevin",
    "ModelBH_arctangent",
    "ModelBH_exponential",
    "ModelBH_linear_sat",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "MatEconomical": "mat_economical",
        "MatElectrical": "mat_electrical",
        "MatHT": "mat_ht",
        "MatMagnetics": "mat_magnetics",
        "MatStructural": "mat_structural",
        "Material": "material",
        "ModelBH": "model_bh",
        "ModelBH_arctangent": "model_bh_arctangent",
        "ModelBH_exponential": "model_bh_exponential",
        "ModelBH_Langevin": "model_bh_langevin",
        "ModelBH_linear_sat": "model_bh_linear_sat",
    },
)
