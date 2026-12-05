"""Retrocompatibility of the pyleecan files, on the class lookup given.

From the legacy Functions/Load/retrocompatibility.py, hand-written since
Phase 2.
"""

from collections.abc import Callable
from contextvars import ContextVar
from logging import getLogger

import numpy as np

from pyleecan._core.errors import RetroCompatibilityError
from pyleecan._core.io.encoding import object_data
from pyleecan._core.config.loggers import GUI_LOG_NAME
from pyleecan.machine.utils.labels import HOLEM_LAB, HOLEV_LAB

_IMPORT_CLASS: ContextVar[Callable[[str], type] | None] = ContextVar(
    "import_class", default=None
)
"""Class lookup of the backend during convert_init_dict"""


def _import_class(name):
    """Class of the backend of the conversion in progress."""
    import_class = _IMPORT_CLASS.get()
    if import_class is None:
        raise RetroCompatibilityError(
            "convert_init_dict needs the class lookup of the backend (import_class) "
            "to convert " + name
        )
    return import_class(name)


NORMALIZATION_CLASS_NAMES = {
    "Norm_ref": "NormRef",
    "Norm_affine": "NormAffine",
    "Norm_func": "NormFunc",
    "Norm_indices": "NormIndices",
    "Norm_vector": "NormVector",
}
"""{class name of a normalization in the old files: class name today}"""


Normalization_VERSION = "1.5.2"
"""Version of pyleecan which renamed the normalization classes: older files are converted"""


def convert_normalization(init_dict):
    """Update an old normalization class name in place."""
    class_name = init_dict.get("__class__")
    if class_name in NORMALIZATION_CLASS_NAMES:
        init_dict["__class__"] = NORMALIZATION_CLASS_NAMES[class_name]


def convert_init_dict(init_dict, import_class=None):
    """Convert an init_dict from an old version of pyleecan to the current one
    (modification in place).

    Parameters
    ----------
    init_dict : dict
        The dictionnary to update
    import_class : function
        Class lookup of the backend (name -> class), for the conversions
        building objects
    """
    if import_class is None:
        from pyleecan._core.class_lookup import LOOKUP

        import_class = LOOKUP.import_class

    # Check file version to know what to update
    token = _IMPORT_CLASS.set(import_class)
    try:
        if "__version__" in init_dict:
            file_version = init_dict["__version__"].split("_")[1]
        else:
            file_version = None
        update_dict = create_update_dict(file_version)
        # If nothing to update, search is not called
        if any(update_dict.values()):
            _search_and_update(init_dict, None, None, update_dict)
    finally:
        _IMPORT_CLASS.reset(token)


def _search_and_update(obj_dict, parent, parent_index, update_dict):
    """Scan a dict and its sub dict to update the content
    (update in place).

    Parameters
    ----------
    obj_dict : dict
        Dictionnary of the object to update
    parent : dict/list
        Object containing the obj_dict (to update)
    parent_index : str/int
        Key or index of the obj_dict in the parent
    update_dict : dict
        Dictionnary Key: What to update, value: is update needed

    """
    # add to list for later conversion
    if update_dict["Normalization"]:
        convert_normalization(obj_dict)
    if update_dict["Mechanics"]:
        if is_struct_dict(obj_dict):
            convert_struct(obj_dict)
        convert_mechanics_class(obj_dict)
    if update_dict["HoleUD"] and is_HoleUD_dict(obj_dict):
        _converted = convert_HoleUD(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["OP"] and is_OP_dict(obj_dict):
        _converted = convert_OP(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["OP_matrix"] and is_OP_matrix_dict(obj_dict):
        _converted = convert_OP_matrix(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["Winding"] and is_Winding_dict(obj_dict):
        if (
            isinstance(parent, dict)
            and "slot" in parent.keys()
            and "Zs" in parent["slot"].keys()
        ):
            # Add Zs for wind_mat generation
            obj_dict["Zs"] = parent["slot"]["Zs"]
        _converted = convert_Winding(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["Yoke_Notch"] and is_yoke_notch(obj_dict):
        move_yoke_notch(obj_dict)
    elif update_dict["VarParam"] and is_VarParam_dict(obj_dict):
        obj_dict["__class__"] = "VarParamSweep"
    elif update_dict["OptiConstraint"] and is_OptiConstraint_dict(obj_dict):
        _converted = convert_opticonstraint(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["OptiDesignVar"] and is_OptiDesignVar_dict(obj_dict):
        _converted = convert_optidesignvar(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["WmagHmag"] and is_Wmag_Hmag(obj_dict):
        _converted = convert_Wmag_Hmag(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)
    elif update_dict["MeshSolution"] and is_MeshSolution_dict(obj_dict):
        _converted = convert_meshsolution_mesh(obj_dict)
        if not isinstance(_converted, dict):
            _converted = object_data(_converted)
        if _converted is not obj_dict:
            obj_dict.clear()
            obj_dict.update(_converted)

    def visit(value, parent, index):
        if isinstance(value, dict):
            _search_and_update(value, parent, index, update_dict)
        elif isinstance(value, list):
            for index, item in enumerate(value):
                if isinstance(item, (dict, list)):  # Not called for each number
                    visit(item, value, index)

    for key, value in obj_dict.items():
        if isinstance(value, (dict, list)):
            visit(value, obj_dict, key)


############################################
# V 1.3.8 => 1.4.0
# moved yoke_notch to notch (list)
############################################
Yoke_Notch_VERSION = "1.4.0"
"""Version of pyleecan which moved yoke_notch to notch: older files are converted"""


def is_yoke_notch(obj_dict):
    """Check if the object need to be updated for yoke_notch."""
    return (
        "__class__" in obj_dict.keys()
        and "yoke_notch" in obj_dict.keys()
        and "notch" in obj_dict.keys()
        and obj_dict["yoke_notch"]
    )


def move_yoke_notch(obj_dict):
    """Move all yoke notches to notch property and set notch.is_yoke property to True."""
    # create notch list if not existent
    if obj_dict["notch"] is None:
        obj_dict["notch"] = []

    # move yoke notches to notch property
    while obj_dict["yoke_notch"]:
        yoke_notch = obj_dict["yoke_notch"].pop(0)
        obj_dict["notch"].append(yoke_notch)
        # set is_bore property to True
        if isinstance(yoke_notch, dict):
            yoke_notch["notch_shape"]["is_bore"] = False


############################################
# V 1.3.9 => 1.4.0
# Introducing OP_matrix object
############################################
OP_MAT_VERSION = "1.4.0"
"""Version of pyleecan which introduced OPMatrix: older files are converted"""


def is_OP_matrix_dict(obj_dict):
    """Check if the object need to be updated for OP_matrix."""
    return (
        "__class__" in obj_dict.keys()
        and "VarLoad" in obj_dict["__class__"]
        and "type_OP_matrix" in obj_dict.keys()
    )


def convert_OP_matrix(obj_dict):
    """VarLoad data with an OPMatrix, from type_OP_matrix and OP_matrix."""
    OPMatrix = _import_class("OPMatrix")

    OP_mat_obj = OPMatrix()
    type_OP_matrix = obj_dict.pop("type_OP_matrix")
    if type_OP_matrix is None:
        type_OP_matrix = 1  # Default is Id/Iq

    if type_OP_matrix == 0:
        arg_list = ["N0", "I0", "Phi0"]
    elif type_OP_matrix == 1:
        arg_list = ["N0", "Id", "Iq"]
    elif type_OP_matrix == 2:
        arg_list = ["N0", "U0", "slip"]
    else:
        raise Exception(
            "Error in retrocompatibility: type_OP_matrix=="
            + str(type_OP_matrix)
            + " doesn't exist"
        )
    OP_matrix = obj_dict.pop("OP_matrix")
    if OP_matrix is None:
        obj_dict["OP_matrix"] = None
    else:
        OP_matrix = np.array(OP_matrix)
        if OP_matrix.shape[1] == 4:
            arg_list.append("Tem")
        elif OP_matrix.shape[1] == 5:
            arg_list.extend(["Tem", "Pem"])
        OP_mat_obj.set_OP_array(OP_matrix, *arg_list)
        obj_dict["OP_matrix"] = OP_mat_obj
    return obj_dict


############################################
# V 1.3.7 => 1.3.8
# Introducing OP object (assume all is OPdq)
############################################
OP_VERSION = "1.3.8"
"""Version of pyleecan which introduced the OP classes: older files are converted"""


def is_OP_dict(obj_dict):
    """Check if the object need to be updated for OP."""
    return (
        "__class__" in obj_dict.keys()
        and ("Input" in obj_dict["__class__"] or obj_dict["__class__"] == "OutElec")
        and "Id_ref" in obj_dict.keys()
    )


def convert_OP(obj_dict):
    """Input data with an OPdq, from N0, Id_ref, Iq_ref and Tem_av_ref."""
    OPdq = _import_class("OPdq")

    obj_dict_new = obj_dict.copy()
    N0 = obj_dict_new.pop("N0")
    Id = obj_dict_new.pop("Id_ref")
    Iq = obj_dict_new.pop("Iq_ref")
    Tem = obj_dict_new.pop("Tem_av_ref")
    class_obj = obj_dict_new
    OP = OPdq(N0=N0, Id_ref=Id, Iq_ref=Iq, Tem_av_ref=Tem)
    class_obj["OP"] = OP
    return class_obj


############################################
# V  1.3.2 = > 1.3.3
# Updating HoleUD surface label
# Label reorganization
############################################
HoleUD_VERSION = "1.3.3"
"""Version of pyleecan which changed the labels of HoleUD: older files are converted"""


def is_HoleUD_dict(obj_dict):
    """Check if the object need to be updated for HoleUD."""
    if "__class__" in obj_dict.keys() and obj_dict["__class__"] == "HoleUD":
        # Old label : Hole_Rotor_R0_T0_S0
        # Old label : HoleMagnet_Rotor_Parallel_N_R0_T0_S0
        return (
            bool(obj_dict.get("surf_list"))
            and len(obj_dict["surf_list"][0]["label"].split("_")) > 3
        )
    else:
        return False


def convert_HoleUD(hole_dict):
    """Update the content of the dict and instantiate object."""
    getLogger(GUI_LOG_NAME).info(
        "Old machine version detected, Updating the HoleUD object"
    )
    # Copy dict to keep original version
    hole_dict_new = hole_dict.copy()
    for ii in range(len(hole_dict["surf_list"])):
        if "HoleMagnet" in hole_dict["surf_list"][ii]["label"]:
            hole_dict_new["surf_list"][ii]["label"] = HOLEM_LAB
        else:
            hole_dict_new["surf_list"][ii]["label"] = HOLEV_LAB
    # Instantiate object
    return {**hole_dict_new, "__class__": "HoleUD"}


######################
# v 1.2.1 => 1.2.2
# Winding star of slot
######################
WIND_VERSION = "1.2.2"
"""Version of pyleecan which changed the windings: older files are converted"""


def is_Winding_dict(obj_dict):
    """Check if the object need to be updated for Winding."""
    return (
        "__class__" in obj_dict.keys()
        and obj_dict["__class__"]
        in [
            "WindingCW1L",
            "WindingCW2LR",
            "WindingCW2LT",
            "WindingDW1L",
            "WindingDW2L",
        ]
        or "__class__" in obj_dict.keys()
        and obj_dict["__class__"]
        in [
            "Winding",
            "WindingUD",
            "WindingSC",
        ]
        and "Npcpp" in obj_dict.keys()
    )


def convert_Winding(wind_dict):
    """Update the old Winding classes to WindingUD."""
    getLogger(GUI_LOG_NAME).info(
        "Old machine version detected, Updating the Winding object"
    )
    # Copy dict to keep original version
    wind_dict_new = wind_dict.copy()
    # Update Npcpp
    if "Npcpp" in wind_dict_new.keys():
        wind_dict_new["Npcp"] = wind_dict_new.pop("Npcpp")

    # Update user_wind_mat
    if wind_dict_new["__class__"] == "WindingUD":
        if "user_wind_mat" in wind_dict_new.keys():
            wind_dict_new["wind_mat"] = wind_dict_new["user_wind_mat"]

    # Update class
    if wind_dict_new["__class__"] in [
        "WindingCW1L",
        "WindingCW2LR",
        "WindingCW2LT",
        "WindingDW1L",
        "WindingDW2L",
    ]:
        # Load Winding main parameters
        if "qs" in wind_dict_new.keys():
            qs = wind_dict_new["qs"]
        else:
            qs = 3
        if "p" in wind_dict_new.keys():
            p = wind_dict_new["p"]
        else:
            p = 3
        if "coil_pitch" in wind_dict_new.keys():
            coil_pitch = wind_dict_new["coil_pitch"]
        else:
            coil_pitch = 0
        if "Ntcoil" in wind_dict_new.keys():
            Ntcoil = wind_dict_new["Ntcoil"]
        else:
            Ntcoil = 1

        if (
            qs is None
            or p is None
            or coil_pitch is None
            or "Zs" not in wind_dict_new
            or wind_dict_new["Zs"] is None
        ):
            # Winding not fully defined => Use Star of slot
            return {**wind_dict_new, "__class__": "Winding"}
        else:
            # Generate old Winding matrix as UD
            old_class = wind_dict["__class__"]
            WindingUD = _import_class("WindingUD")

            new_wind = WindingUD(qs=qs, p=p, Ntcoil=Ntcoil, coil_pitch=coil_pitch)
            try:
                if old_class == "WindingCW1L":
                    new_wind.init_as_CW1L(Zs=wind_dict["Zs"])
                elif old_class == "WindingCW2LR":
                    new_wind.init_as_CW2LR(Zs=wind_dict["Zs"])
                elif old_class == "WindingCW2LT":
                    new_wind.init_as_CW2LT(Zs=wind_dict["Zs"])
                elif old_class == "WindingDW1L":
                    new_wind.init_as_DWL(Zs=wind_dict["Zs"], nlay=1)
                elif old_class == "WindingDW2L":
                    new_wind.init_as_DWL(Zs=wind_dict["Zs"], nlay=2)
                return new_wind
            except Exception:
                # Not able to generate winding matrix => Star of Slot
                return {**wind_dict_new, "__class__": "Winding"}

    else:
        return wind_dict_new


######################
# v 1.4.1 => 1.4.2
# VarParam is now VarParamSweep
######################
VARPARAM_VERSION = "1.4.2"
"""Version of pyleecan which introduced VarParamSweep: older files are converted"""


def is_VarParam_dict(obj_dict):
    """Check if the object need to be updated for Winding."""
    return "__class__" in obj_dict.keys() and obj_dict["__class__"] in [
        "VarParam",
    ]


def rename_varparam(varparam_dict):
    """Update the old VarParam class to VarParamSweep."""
    getLogger(GUI_LOG_NAME).info(
        "Old machine version detected, Updating the VarParam object"
    )
    # Copy dict to keep original version
    varparam_dict_new = varparam_dict.copy()
    # Instantiate object
    return {**varparam_dict_new, "__class__": "VarParamSweep"}


######################
# v 1.4.1 => 1.4.2
# VarParam is now VarParamSweep
######################
OptiConstraint_VERSION = "1.4.2"
"""Version of pyleecan which changed OptiConstraint: older files are converted"""


def is_OptiConstraint_dict(obj_dict):
    """Check if the object need to be updated for OptiConstraint."""
    return (
        "__class__" in obj_dict.keys()
        and obj_dict["__class__"]
        in [
            "OptiConstraint",
        ]
        and "get_variable" in obj_dict.keys()
    )


def convert_opticonstraint(opticonstraint_dict):
    """Update the old OptiConstraint to the new one inherited from DataKeeper without get_variable."""
    getLogger(GUI_LOG_NAME).info(
        "Old machine version detected, Updating the OptiConstraint object"
    )
    # Copy dict to keep original version
    opticonstraint_dict_new = opticonstraint_dict.copy()
    opticonstraint_dict_new["keeper"] = opticonstraint_dict_new["get_variable"]
    del opticonstraint_dict_new["get_variable"]
    # Instantiate object
    return {**opticonstraint_dict_new, "__class__": "OptiConstraint"}


######################
# v 1.4.1 => 1.4.2
# VarParam is now VarParamSweep
######################
OptiDesignVar_VERSION = "1.4.2"
"""Version of pyleecan which changed OptiDesignVar: older files are converted"""


def is_OptiDesignVar_dict(obj_dict):
    """Check if the object need to be updated for OptiDesignVar."""
    return "__class__" in obj_dict.keys() and obj_dict["__class__"] in [
        "OptiDesignVar",
    ]


def convert_optidesignvar(optidesignvar_dict):
    """Update the old OptiDesignVar to the new ones OptiDesignVarSet & OptiDesignVarInterval."""
    getLogger(GUI_LOG_NAME).info(
        "Old machine version detected, Updating the OptiDesignVar object"
    )
    # Copy dict to keep original version
    optidesignvar_dict_new = optidesignvar_dict.copy()

    if optidesignvar_dict_new["type_var"] == "set":
        del optidesignvar_dict_new["type_var"]
        return {**optidesignvar_dict_new, "__class__": "OptiDesignVarSet"}
    else:
        del optidesignvar_dict_new["type_var"]
        return {**optidesignvar_dict_new, "__class__": "OptiDesignVarInterval"}


######################
# v 1.5.1 => 1.5.2
# Wmag/Hmag renamed as W1/H1
######################
WmagRenaming_VERSION = "1.5.2"
"""Version of pyleecan which renamed Wmag and Hmag as W1 and H1: older files are converted"""


def is_Wmag_Hmag(obj_dict):
    """Check if the object need to be updated for Hmag/Wmag."""
    return "__class__" in obj_dict.keys() and (
        "Hmag" in obj_dict.keys() or "Wmag" in obj_dict.keys()
    )


def convert_Wmag_Hmag(Wmag_Hmag_dict):
    """Update the old Wmag_Hmag_dict to the new W1_H1_dict."""
    getLogger(GUI_LOG_NAME).info("Old machine version detected, Updating Wmag_Hmag")
    # Copy dict to keep original version
    Wmag_Hmag_dict_news = Wmag_Hmag_dict.copy()

    if (
        Wmag_Hmag_dict_news["__class__"] == "SlotM18"
        or Wmag_Hmag_dict_news["__class__"] == "SlotM19"
    ):
        if "Hmag" in Wmag_Hmag_dict_news.keys():
            Wmag_Hmag_dict_news["H0"] = Wmag_Hmag_dict_news.pop("Hmag")

    else:
        if "Hmag" in Wmag_Hmag_dict_news.keys():
            Wmag_Hmag_dict_news["H1"] = Wmag_Hmag_dict_news.pop("Hmag")

        if "Wmag" in Wmag_Hmag_dict.keys():
            Wmag_Hmag_dict_news["W1"] = Wmag_Hmag_dict_news.pop("Wmag")

    return Wmag_Hmag_dict_news


######################
# v 1.5.0 => 1.5.1
# MeshSolution.mesh is now a single mesh instead of a list of meshes
######################
MeshSolution_VERSION = "1.5.1"
"""Version of pyleecan where MeshSolution has one mesh: older files are converted"""


def is_MeshSolution_dict(obj_dict):
    """Check if the object need to be updated for MeshSolution."""
    return "__class__" in obj_dict.keys() and obj_dict["__class__"] in [
        "MeshSolution",
    ]


def convert_meshsolution_mesh(meshsolution_dict):
    """Update MeshSolution with a single mesh."""
    getLogger(GUI_LOG_NAME).info(
        "Old simulation version detected, Updating the MeshSolution object"
    )
    # Copy dict to keep original version
    meshsolution_dict_new = meshsolution_dict.copy()

    if isinstance(meshsolution_dict_new.get("mesh"), list):
        if len(meshsolution_dict_new["mesh"]) == 0:
            meshsolution_dict_new["mesh"] = None
        elif len(meshsolution_dict_new["mesh"]) == 1:
            meshsolution_dict_new["mesh"] = meshsolution_dict_new["mesh"][0]
        else:
            raise RetroCompatibilityError(
                f"MeshSolution object only supports one mesh for version >= {MeshSolution_VERSION}"
            )

    # Convert list of solution stored in solution to dict of solution stored in solution_dict
    list_solution = meshsolution_dict_new.get("solution", None)
    if isinstance(list_solution, list):
        list_label = [solution["label"] for solution in list_solution]

        # Check if solution labels are unique
        if len(set(list_label)) == len(list_label):
            meshsolution_dict_new["solution_dict"] = {
                solution["label"]: solution for solution in list_solution
            }
        else:  # Duplicated labels
            getLogger(GUI_LOG_NAME).warning(
                f'MeshSolution constains solutions with same label, instancing solution_dict with "{meshsolution_dict_new["label"]}_i"'
            )
            meshsolution_dict_new["solution_dict"] = {
                f"{meshsolution_dict_new['label']}_{k}": solution
                for k, solution in enumerate(list_solution, 1)
            }

        del meshsolution_dict_new["solution"]

    return {**meshsolution_dict_new, "__class__": "MeshSolution"}


############################################
# v2: structural model renamed mechanics
############################################
Mechanics_VERSION = "2.0.0"
"""Version of pyleecan which renamed the structural model mechanics: older files are converted"""

MECHANICS_CLASS_NAMES = {
    "OutStruct": "OutMech",
    "StructElmer": "StressElmer",
    "Structural": "Stress",
}
"""{class name of the structural model in the old files: class name today}"""


def is_struct_dict(obj_dict):
    """Check if the object is a simulation or an output with the field struct of the structural model
    (not the struct of a material: its mechanical properties)."""
    if "struct" not in obj_dict or obj_dict.get("__class__") == "Material":
        return False
    value = obj_dict["struct"]
    if isinstance(value, dict):
        return value.get("__class__") in MECHANICS_CLASS_NAMES
    return value is None


def convert_struct(obj_dict):
    """Field struct renamed mech (in place): OutStruct -> OutMech, a structural model ->
    Mechanics(stress=StressElmer(...)) (Structural: Mechanics())."""
    value = obj_dict.pop("struct")
    if isinstance(value, dict):
        class_name = value["__class__"]
        value.pop(
            "logger_name", None
        )  # Logger of the structural model: the default one
        if class_name == "OutStruct":
            value["__class__"] = "OutMech"
        elif class_name == "StructElmer":
            value["__class__"] = "StressElmer"
            value = {"__class__": "Mechanics", "stress": value}
        else:  # Structural (abstract)
            value = {"__class__": "Mechanics"}
    obj_dict["mech"] = value


def convert_mechanics_class(obj_dict):
    """Update a class name of the structural model in place (objects saved alone)."""
    class_name = obj_dict.get("__class__")
    if class_name in MECHANICS_CLASS_NAMES:
        obj_dict["__class__"] = MECHANICS_CLASS_NAMES[class_name]


def is_before_version(ref_version: str, check_version: str) -> bool:
    """Check if a version str is before another version str.

    Parameters
    ----------
    ref_version : str
        Reference version to compare with ("1.2.3" for instance)
    check_version : str
        Version to check if before reference ("1.3.4" for instance)

    Returns
    -------
    is_before : bool
        True if check_version is before ref_version
    """
    if ref_version == check_version:
        return False

    ref_list = [int(val) for val in ref_version.split(".")]
    check_list = [int(val) for val in check_version.split(".")]

    for ii in range(len(check_list)):
        if len(ref_list) < ii + 1:
            return False
        if ref_list[ii] > check_list[ii]:
            return True
        elif ref_list[ii] < check_list[ii]:
            return False

    # Case 2.1.14.2 vs 2.1.14
    return len(ref_list) > len(check_list)


# Match object type with compatibility change version
OBJECT_VERSION_DICT = {
    "Winding": WIND_VERSION,
    "HoleUD": HoleUD_VERSION,
    "OP": OP_VERSION,
    "OP_matrix": OP_MAT_VERSION,
    "Yoke_Notch": Yoke_Notch_VERSION,
    "VarParam": VARPARAM_VERSION,
    "OptiConstraint": OptiConstraint_VERSION,
    "OptiDesignVar": OptiDesignVar_VERSION,
    "WmagHmag": WmagRenaming_VERSION,
    "MeshSolution": MeshSolution_VERSION,
    "Normalization": Normalization_VERSION,
    "Mechanics": Mechanics_VERSION,
}
"""{object to convert: version of pyleecan of its last change}"""


def create_update_dict(file_version):
    """Create a dict to know which parameter to update.

    Parameters
    ----------
    file_version : str
        Version of the file to update

    Returns
    -------
    update_dict : dict
        Dictionnary Key: What to update, value: is update needed
    """

    # Set every parameter to update if the version is not defined
    if file_version is None:
        update_dict = {class_obj: True for class_obj in OBJECT_VERSION_DICT.keys()}
    else:
        update_dict = {
            class_obj: is_before_version(version, file_version)
            for class_obj, version in OBJECT_VERSION_DICT.items()
        }

    return update_dict
