"""Support shared by the class implementations (pyleecan._core)."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest

from pyleecan._core import class_lookup
from pyleecan._core import class_lookup as _import
from pyleecan._core.base import PyleecanBase, is_pyleecan_class
from pyleecan._core.class_info import PYLEECAN_BASES, ClassInfo
from pyleecan._core.class_lookup import (
    ClassLookup,
    class_module_name,
    find_module_paths,
)
from pyleecan._core.errors import CheckTypeError, InitUnKnowClassError

CLASS_DIR = Path(import_module(_import.LOOKUP.package).__file__).parent
COMMON_DIR = Path(class_lookup.__file__).parent


@pytest.mark.parametrize(
    "class_name, module_name",
    [
        ("LamSlotWind", "lam_slot_wind"),
        ("EEC_SCIM", "eec_scim"),
        ("SlotW11_2", "slot_w11_2"),
        ("ElecLUTdq", "elec_lut_dq"),
        ("Data1D", "data_1d"),  # special name
        ("OPdq", "op_dq"),  # special name
    ],
)
def test_class_module_name(class_name, module_name):
    assert class_module_name(class_name) == module_name


def test_bases_share_the_marker():
    for base in PYLEECAN_BASES:
        assert issubclass(base, PyleecanBase)
        assert not is_pyleecan_class(base)


def test_is_pyleecan_class():
    from pyleecan.geometry.segment import Segment

    assert is_pyleecan_class(Segment)
    assert not is_pyleecan_class(Segment())
    assert not is_pyleecan_class(int)


def test_class_bases():
    """The package holds only classes of its own base."""
    for name in ("Segment", "SurfLine", "LamSlotWind", "Simu1", "MagFEMM"):
        assert issubclass(_import.LOOKUP.import_class(name), PYLEECAN_BASES), name


def test_lookup_bound_to_package():
    """The lookup is bound to the package of the classes."""
    assert isinstance(_import.LOOKUP, ClassLookup)
    assert _import.LOOKUP.package == "pyleecan"
    assert _import.LOOKUP.module_paths() == find_module_paths(CLASS_DIR)
    lam = _import.import_class("LamSlotWind")
    assert lam.__module__ == "pyleecan.machine.lam_slot_wind"
    assert _import.LamSlotWind is lam  # lazy module attribute


def test_lookup_legacy_and_unknown_names():
    assert _import.import_class("Norm_ref").__name__ == "NormRef"
    with pytest.raises(InitUnKnowClassError):
        _import.import_class("NotAPyleecanClass")
    with pytest.raises(InitUnKnowClassError):
        _import.import_class("_private")
    with pytest.raises(AttributeError):
        _import.NotAPyleecanClass  # noqa: B018 (the access raises)


def test_lookup_rejects_duplicate_module(tmp_path):
    for subpackage in ("a", "b"):
        (tmp_path / subpackage).mkdir()
        (tmp_path / subpackage / "__init__.py").write_text("")
        (tmp_path / subpackage / "segment.py").write_text("")
    with pytest.raises(ImportError):
        find_module_paths(tmp_path, ("a", "b"))


def test_lookup_nested_package():
    """A package of classes can be in a folder (interfaces)."""
    assert find_module_paths(CLASS_DIR)["solver_input_file"] == (
        "interfaces.elmer.solver_input_file"
    )
    cls = _import.import_class("SolverInputFile")
    assert cls.__module__ == "pyleecan.interfaces.elmer.solver_input_file"


def test_class_info_bound_to_package():
    class_dict = ClassInfo().get_dict()
    assert len(class_dict) == len(find_module_paths(CLASS_DIR))
    assert class_dict["LamSlotWind"]["module"].startswith("pyleecan.")
    assert class_dict["LamSlotWind"]["mother"] == "LamSlot"
    assert "LamSlotWind" in class_dict["Lamination"]["daughters"]


def test_shared_errors():
    """The legacy checks raise the shared errors."""
    from pyleecan._core import check

    with pytest.raises(CheckTypeError):
        check.check_var("x", "a", "float")


def test_check_imported_type():
    """A type given with its module ("numpy.ndarray") is imported and checked."""
    from pyleecan._core import check

    check.check_var("x", np.zeros(2), "numpy.ndarray")
    with pytest.raises(CheckTypeError):
        check.check_var("x", [0.0, 0.0], "numpy.ndarray")


def test_support_moved_out_of_the_classes():
    for name in ("_check.py", "_error.py", "_femm_handler.py", "_parent_types.py"):
        assert not (CLASS_DIR / name).exists(), name
    for name in ("check.py", "errors.py"):
        assert (COMMON_DIR / name).is_file(), name


def test_method_errors_are_shared():
    """The methods raise the shared error class (errors.py)."""
    from pyleecan._core.errors import PointSegmentError

    with pytest.raises(PointSegmentError):
        _import.import_class("Segment")(begin=0, end=0).check()
