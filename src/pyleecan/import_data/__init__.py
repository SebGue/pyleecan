"""Generated classes of the import_data sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.import_data import Import``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.import_data.import_ import Import as Import
    from pyleecan.Classes_pydantic.import_data.import_data import ImportData as ImportData
    from pyleecan.Classes_pydantic.import_data.import_gen_matrix_sin import ImportGenMatrixSin as ImportGenMatrixSin
    from pyleecan.Classes_pydantic.import_data.import_gen_pwm import ImportGenPWM as ImportGenPWM
    from pyleecan.Classes_pydantic.import_data.import_gen_tooth_saw import ImportGenToothSaw as ImportGenToothSaw
    from pyleecan.Classes_pydantic.import_data.import_gen_vect_lin import ImportGenVectLin as ImportGenVectLin
    from pyleecan.Classes_pydantic.import_data.import_gen_vect_sin import ImportGenVectSin as ImportGenVectSin
    from pyleecan.Classes_pydantic.import_data.import_matlab import ImportMatlab as ImportMatlab
    from pyleecan.Classes_pydantic.import_data.import_matrix import ImportMatrix as ImportMatrix
    from pyleecan.Classes_pydantic.import_data.import_matrix_val import ImportMatrixVal as ImportMatrixVal
    from pyleecan.Classes_pydantic.import_data.import_matrix_xls import ImportMatrixXls as ImportMatrixXls
    from pyleecan.Classes_pydantic.import_data.import_mesh_mat import ImportMeshMat as ImportMeshMat
    from pyleecan.Classes_pydantic.import_data.import_mesh_unv import ImportMeshUnv as ImportMeshUnv
    from pyleecan.Classes_pydantic.import_data.import_vector_field import ImportVectorField as ImportVectorField

__all__ = [
    "Import",
    "ImportData",
    "ImportGenMatrixSin",
    "ImportGenPWM",
    "ImportGenToothSaw",
    "ImportGenVectLin",
    "ImportGenVectSin",
    "ImportMatlab",
    "ImportMatrix",
    "ImportMatrixVal",
    "ImportMatrixXls",
    "ImportMeshMat",
    "ImportMeshUnv",
    "ImportVectorField",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Import": "import_",
        "ImportData": "import_data",
        "ImportGenMatrixSin": "import_gen_matrix_sin",
        "ImportGenPWM": "import_gen_pwm",
        "ImportGenToothSaw": "import_gen_tooth_saw",
        "ImportGenVectLin": "import_gen_vect_lin",
        "ImportGenVectSin": "import_gen_vect_sin",
        "ImportMatlab": "import_matlab",
        "ImportMatrix": "import_matrix",
        "ImportMatrixVal": "import_matrix_val",
        "ImportMatrixXls": "import_matrix_xls",
        "ImportMeshMat": "import_mesh_mat",
        "ImportMeshUnv": "import_mesh_unv",
        "ImportVectorField": "import_vector_field",
    },
)
