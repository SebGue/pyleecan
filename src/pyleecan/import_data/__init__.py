"""Generated classes of the import_data sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.import_data import Import``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.import_data.import_ import Import
    from pyleecan.import_data.import_data import ImportData
    from pyleecan.import_data.import_gen_matrix_sin import ImportGenMatrixSin
    from pyleecan.import_data.import_gen_pwm import ImportGenPWM
    from pyleecan.import_data.import_gen_tooth_saw import ImportGenToothSaw
    from pyleecan.import_data.import_gen_vect_lin import ImportGenVectLin
    from pyleecan.import_data.import_gen_vect_sin import ImportGenVectSin
    from pyleecan.import_data.import_matlab import ImportMatlab
    from pyleecan.import_data.import_matrix import ImportMatrix
    from pyleecan.import_data.import_matrix_val import ImportMatrixVal
    from pyleecan.import_data.import_matrix_xls import ImportMatrixXls
    from pyleecan.import_data.import_mesh_mat import ImportMeshMat
    from pyleecan.import_data.import_mesh_unv import ImportMeshUnv
    from pyleecan.import_data.import_vector_field import ImportVectorField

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
