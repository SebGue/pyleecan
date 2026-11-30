"""Generated classes of the material sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.material import MatEconomical``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.material.mat_economical import MatEconomical as MatEconomical
    from pyleecan.Classes_pydantic.material.mat_electrical import MatElectrical as MatElectrical
    from pyleecan.Classes_pydantic.material.mat_ht import MatHT as MatHT
    from pyleecan.Classes_pydantic.material.mat_magnetics import MatMagnetics as MatMagnetics
    from pyleecan.Classes_pydantic.material.mat_structural import MatStructural as MatStructural
    from pyleecan.Classes_pydantic.material.material import Material as Material
    from pyleecan.Classes_pydantic.material.model_bh import ModelBH as ModelBH
    from pyleecan.Classes_pydantic.material.model_bh_arctangent import ModelBH_arctangent as ModelBH_arctangent
    from pyleecan.Classes_pydantic.material.model_bh_exponential import ModelBH_exponential as ModelBH_exponential
    from pyleecan.Classes_pydantic.material.model_bh_langevin import ModelBH_Langevin as ModelBH_Langevin
    from pyleecan.Classes_pydantic.material.model_bh_linear_sat import ModelBH_linear_sat as ModelBH_linear_sat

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
