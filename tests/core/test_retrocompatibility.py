# -*- coding: utf-8 -*-


from os.path import isfile, join

import pytest
from numpy import array_equal
from pyleecan._core.equality import differences
from pyleecan.definitions import DATA_DIR
from pyleecan._core.io.load import load
from pyleecan._core.io.retrocompatibility import convert_init_dict, is_before_version, convert_Wmag_Hmag, is_Wmag_Hmag
from tests._test_paths import TEST_DATA_DIR


def test_legacy_loading_keeps_normalization_class_names():
    data = {
        "__class__": "Data",
        "__version__": "pyleecan_99.0.0",
        "normalizations": {"axis": {"__class__": "Norm_vector", "vector": [1, 2]}},
    }
    convert_init_dict(data)
    assert data["normalizations"]["axis"]["__class__"] == "Norm_vector"

# 4: OP_matrix convertion (ndarray to object)
OPM_list = list()
OPM_list.append(  # VarParam of VarLoadCurrent (OP Id/Iq)
    {
        "ref": join(
            TEST_DATA_DIR,
            "retrocompatibility",
            "op_matrix",
            "new",
            "test_multi_multi.json",
        ),
        "old": join(
            TEST_DATA_DIR,
            "retrocompatibility",
            "op_matrix",
            "old",
            "test_multi_multi.json",
        ),
    }
)
OPM_list.append(  # VarLoadCurrent (I0/Phi0/Tem)
    {
        "ref": join(
            TEST_DATA_DIR, "retrocompatibility", "op_matrix", "new", "test_varload.json"
        ),
        "old": join(
            TEST_DATA_DIR, "retrocompatibility", "op_matrix", "old", "test_varload.json"
        ),
    }
)

# 3: HoleUD convertion (label update)
hole_list = list()
hole_list.append(  # WindingCW1L
    {
        "ref": join(DATA_DIR, "machine", "BMW_i3.json"),
        "old": join(TEST_DATA_DIR, "retrocompatibility", "label", "BMW_i3.json"),
    }
)

# VarParam convertion (rename to VarParamSweep)
varparam_list = list()
varparam_list.append(
    {
        "ref": join(
            TEST_DATA_DIR, "retrocompatibility", "var_param", "VarParam_ref.json"
        ),
        "old": join(
            TEST_DATA_DIR, "retrocompatibility", "var_param", "VarParam_old.json"
        ),
    }
)

# OptiConstraint & OptiDesignVar convertion
opti_list = list()
opti_list.append(
    {
        "ref": join(
            TEST_DATA_DIR,
            "retrocompatibility",
            "optimisation",
            "OptiConstraint_and_OptiDesignVar_ref.json",
        ),
        "old": join(
            TEST_DATA_DIR,
            "retrocompatibility",
            "optimisation",
            "OptiConstraint_and_OptiDesignVar_old.json",
        ),
    }
)

# 2: Winding convertion (star of slot)
wind_list = list()
# wind_list.append(  # WindingSC + WindingDW2L
#     {
#         "ref": join(DATA_DIR, "machine", "SCIM_001.json"),
#         "old": join(TEST_DATA_DIR, "retrocompatibility", "winding", "SCIM_001.json"),
#     }
# )
wind_list.append(  # WindingCW1L
    {
        "ref": join(DATA_DIR, "machine", "SPMSM_002.json"),
        "old": join(TEST_DATA_DIR, "retrocompatibility", "winding", "SPMSM_002.json"),
    }
)
wind_list.append(  # WindingCW2LT
    {
        "ref": join(DATA_DIR, "machine", "SPMSM_015.json"),
        "old": join(TEST_DATA_DIR, "retrocompatibility", "winding", "SPMSM_015.json"),
    }
)
wind_list.append(  # WindingUD
    {
        "ref": join(DATA_DIR, "machine", "SPMSM_020.json"),
        "old": join(TEST_DATA_DIR, "retrocompatibility", "winding", "SPMSM_020.json"),
    }
)
# wind_list.append(  # WindingSC + WindingDW2L
#     {
#         "ref": join(DATA_DIR, "machine", "Tesla_S.json"),
#         "old": join(TEST_DATA_DIR, "retrocompatibility", "winding", "Tesla_S.json"),
#     }
# )
wind_list.append(  # WindingDW1L
    {
        "ref": join(DATA_DIR, "machine", "Toyota_Prius.json"),
        "old": join(
            TEST_DATA_DIR, "retrocompatibility", "winding", "Toyota_Prius.json"
        ),
    }
)

Hmag_Wmag_list = list()
Hmag_Wmag_list.append(  # WindingCW1L
    {
        "ref": join(DATA_DIR, "machine", "Benchmark.json"),
        "old": join(
            TEST_DATA_DIR, "retrocompatibility", "wmag_hmag", "Benchmark_old.json"
        ),
    }
)


def test_save_OPM_None_retro():
    """Check that the OP_matrix convertion works with None"""
    simu = load(
        join(
            TEST_DATA_DIR,
            "retrocompatibility",
            "op_matrix",
            "test_OPM_None.json",
        ),
    )
    assert simu.var_simu.OP_matrix is None


@pytest.mark.parametrize("file_dict", OPM_list)
def test_save_OPM_retro(file_dict):
    """Check that the OP_matrix convertion works"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    ref_var = ref.get_var_load()
    old_var = old.get_var_load()
    # Datakeeper were added between the 2 versions
    ref_var.datakeeper_list = []
    old_var.datakeeper_list = []

    # Check old file is converted to current version
    msg = (
        "Error for "
        + ref.name
        + ": "
        + str(differences(ref_var, old_var, "var_load", is_add_value=True))
    )
    assert ref_var == old_var, msg


@pytest.mark.parametrize("file_dict", hole_list)
def test_save_load_hole_retro(file_dict):
    """Check that the HoleUD convertion works"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    hole_ref = ref.rotor.hole[0]
    hole_old = old.rotor.hole[0]

    # Check old file is converted to current version
    msg = "Error for " + ref.name + ": " + str(differences(hole_ref, hole_old, "hole"))
    assert hole_ref == hole_old, msg


@pytest.mark.parametrize("file_dict", wind_list)
def test_save_load_wind_retro(file_dict):
    """Check that the winding convertion works (convert to WindingUD instead of Winding)"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    # Check old file is converted to current version
    if hasattr(ref.rotor, "winding"):
        msg = (
            "Error for "
            + ref.name
            + ": "
            + str(differences(ref.rotor.winding, old.rotor.winding, "rotor.winding"))
        )
        assert ref.rotor.winding == old.rotor.winding, msg

    msg = "Error for " + ref.name
    assert ref.stator.winding.p == old.stator.winding.p, msg
    assert ref.stator.winding.qs == old.stator.winding.qs, msg
    assert ref.stator.winding.Ntcoil == old.stator.winding.Ntcoil, msg
    assert array_equal(
        ref.stator.winding.get_connection_mat(lam=ref.stator),
        -1 * old.stator.winding.get_connection_mat(lam=old.stator),
    ) or array_equal(
        ref.stator.winding.get_connection_mat(lam=ref.stator),
        old.stator.winding.get_connection_mat(lam=old.stator),
    ), msg


@pytest.mark.parametrize("file_dict", varparam_list)
def test_load_varparam(file_dict):
    """Check that the VarParam into VarParamSweep convertion works"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    # Check old file is converted to current version
    msg = "Error for " + ref.name + ": VarParam is not converted into VarParamSweep"
    assert ref.name == old.name, msg


@pytest.mark.parametrize("file_dict", opti_list)
def test_load_opti(file_dict):
    """Check that the OptiConstraint & OptiDesignVar convertion works"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    msg = "Error for OptiConstraint, get_variable is not converted into keeper"
    for ii in range(len(old.problem.constraint)):
        if hasattr(old.problem.constraint[ii], "keeper"):
            assert (
                old.problem.constraint[ii].as_dict()["keeper"]
                == ref.problem.constraint[ii].as_dict()["keeper"]
            )
        else:
            assert False, msg

    msg = "Error for OptiDesignVar, not converted into OptiDesignVarInterval"
    for ii, designvar in enumerate(old.problem.design_var):
        assert isinstance(designvar, type(ref.problem.design_var[ii])), msg


@pytest.mark.parametrize("file_dict", Hmag_Wmag_list)
def test_load_Hmag_Wmag(file_dict):
    """Check that the Hmag_Wmag into Hmag_Wmag convertion works"""
    ref = load(file_dict["ref"])
    old = load(file_dict["old"])

    # Check old file is converted to current version
    assert ref.rotor.slot.W1 == old.rotor.slot.W1
    assert ref.rotor.slot.H1 == old.rotor.slot.H1


def test_fct_Hmag_Wmag():
    """Check that Hmag/Wmag update works for all slots"""

    for ii in range(7):
        test_dict = {
            "H0": 0.1,
            "Hmag": 0.2,
            "W0": 0.3,
            "Wmag": 0.4,
            "Zs": 10,
            "__class__": "SlotM1" + str(ii),
            "is_bore": True,
            "wedge_mat": None,
        }
        assert is_Wmag_Hmag(test_dict)
        updated_dict = convert_Wmag_Hmag(test_dict)
        assert "Hmag" not in updated_dict
        assert "Wmag" not in updated_dict
        assert updated_dict["H1"] == 0.2
        assert updated_dict["W1"] == 0.4

    # SlotM18 case
    test_dict = {
        "Hmag": 0.2,
        "Zs": 10,
        "__class__": "SlotM18",
        "is_bore": True,
        "wedge_mat": None,
    }
    assert is_Wmag_Hmag(test_dict)
    updated_dict = convert_Wmag_Hmag(test_dict)
    assert "Hmag" not in updated_dict
    assert updated_dict["H0"] == 0.2

    # SlotM19 case
    test_dict = {
        "Hmag": 0.2,
        "W0": 0.3,
        "W1": 0.4,
        "Zs": 10,
        "__class__": "SlotM19",
        "is_bore": True,
        "wedge_mat": None,
    }
    assert is_Wmag_Hmag(test_dict)
    updated_dict = convert_Wmag_Hmag(test_dict)
    assert "Hmag" not in updated_dict
    assert updated_dict["H0"] == 0.2


def test_before_version():
    """Check that we can detect previous version"""
    assert is_before_version("1.2.3", "1.2.1")
    assert is_before_version("1.2.3", "1.1.3")
    assert is_before_version("1.2.3", "0.2.3")
    assert not is_before_version("1.2.3", "2.2.3")
    assert not is_before_version("1.2.3", "1.3.0")
    assert not is_before_version("1.2.3", "1.2.4")
    assert not is_before_version("1.2.3", "1.2.3")
    assert not is_before_version("1.2.3", "1.2.3.2")
    assert is_before_version("1.2.3.2", "1.2.3")


if __name__ == "__main__":
    test_save_OPM_None_retro()
    # for file_dict in OPM_list:
    #    test_save_OPM_retro(file_dict)

    # for file_dict in hole_list:
    #     test_save_load_hole_retro(file_dict)

    # for file_dict in wind_list:
    #     test_save_load_wind_retro(file_dict)
    for file_dict in Hmag_Wmag_list:
        test_load_Hmag_Wmag(file_dict)

    print("Done")
