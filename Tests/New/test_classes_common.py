"""Support shared by the class implementations (pyleecan.classes_common)."""

from pathlib import Path

import pytest

from pyleecan.classes_common.base import PyleecanBase, is_generated_class
from pyleecan.classes_common.class_lookup import (
    ClassLookup,
    class_module_name,
    find_module_paths,
)
from pyleecan.classes_common.errors import CheckTypeError, InitUnKnowClassError
from pyleecan.Classes_pydantic import _import
from pyleecan.Classes_pydantic._class_info import PYLEECAN_BASES, ClassInfo
from pyleecan.definitions import MAIN_DIR

CLASS_DIR = Path(MAIN_DIR) / "Classes_pydantic"
COMMON_DIR = Path(MAIN_DIR) / "classes_common"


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
        assert not is_generated_class(base)


def test_is_generated_class():
    from pyleecan.Classes_pydantic.geometry.segment import Segment

    assert is_generated_class(Segment)
    assert not is_generated_class(Segment())
    assert not is_generated_class(int)


def test_class_bases():
    """The package holds only classes of its own base"""
    for name in ("Segment", "SurfLine", "LamSlotWind", "Simu1", "MagFEMM"):
        assert issubclass(_import.LOOKUP.import_class(name), PYLEECAN_BASES), name


def test_lookup_bound_to_package():
    """The lookup of Classes_pydantic is the shared one bound to Classes_pydantic"""
    assert isinstance(_import.LOOKUP, ClassLookup)
    assert _import.LOOKUP.package == "pyleecan.Classes_pydantic"
    assert _import.LOOKUP.module_paths() == find_module_paths(CLASS_DIR)
    lam = _import.import_class("LamSlotWind")
    assert lam.__module__ == "pyleecan.Classes_pydantic.machine.lam_slot_wind"
    assert _import.LamSlotWind is lam  # lazy module attribute


def test_lookup_legacy_and_unknown_names():
    assert _import.import_class("Norm_ref").__name__ == "NormRef"
    with pytest.raises(InitUnKnowClassError):
        _import.import_class("NotAPyleecanClass")
    with pytest.raises(InitUnKnowClassError):
        _import.import_class("_private")
    with pytest.raises(AttributeError):
        _import.NotAPyleecanClass


def test_lookup_rejects_duplicate_module(tmp_path):
    for subpackage in ("a", "b"):
        (tmp_path / subpackage).mkdir()
        (tmp_path / subpackage / "__init__.py").write_text("")
        (tmp_path / subpackage / "segment.py").write_text("")
    with pytest.raises(ImportError):
        find_module_paths(tmp_path)


def test_class_info_bound_to_package():
    class_dict = ClassInfo().get_dict()
    assert len(class_dict) == len(find_module_paths(CLASS_DIR))
    assert class_dict["LamSlotWind"]["module"].startswith("pyleecan.Classes_pydantic.")
    assert class_dict["LamSlotWind"]["mother"] == "LamSlot"
    assert "LamSlotWind" in class_dict["Lamination"]["daughters"]


def test_shared_errors():
    """The legacy checks raise the shared errors"""
    from pyleecan.classes_common import check

    with pytest.raises(CheckTypeError):
        check.check_var("x", "a", "float")


def test_support_moved_out_of_the_classes():
    for name in ("_check.py", "_error.py", "_femm_handler.py", "_parent_types.py"):
        assert not (CLASS_DIR / name).exists(), name
    for name in ("check.py", "errors.py", "femm_handler.py", "parent_types.py"):
        assert (COMMON_DIR / name).is_file(), name


def test_method_errors_are_shared():
    """The methods raise the shared error class (classes_common.errors)"""
    from pyleecan.classes_common.errors import PointSegmentError

    with pytest.raises(PointSegmentError):
        _import.import_class("Segment")(begin=0, end=0).check()


def test_redirect_legacy_method_error_import():
    from pyleecan.Generator.ClassGenerator.New.modernize import (
        _redirect_shared_error_imports,
    )

    source = "from pyleecan.Methods.Geometry.Segment import PointSegmentError, helper\n"
    result = _redirect_shared_error_imports(
        source, "Tests", method_error_names={"PointSegmentError"}
    )
    assert "from pyleecan.Methods.Geometry.Segment import helper" in result
    assert "import PointSegmentError" in result and "_error" in result


def test_redirect_legacy_methods_package_error_import():
    """Errors defined in pyleecan/Methods/__init__.py are shared too"""
    from pyleecan.Generator.ClassGenerator.New.modernize import (
        _redirect_shared_error_imports,
    )

    source = "from pyleecan.Methods import ParentMissingError\n"
    result = _redirect_shared_error_imports(
        source, "Tests", method_error_names={"ParentMissingError"}
    )
    assert "pyleecan.Methods" not in result
    assert "_error import ParentMissingError" in result


def test_redirect_legacy_method_wildcard_error_import():
    """A wildcard import is kept, the shared errors of the module follow it"""
    from pyleecan.Generator.ClassGenerator.New.modernize import (
        _redirect_shared_error_imports,
    )

    source = "from pyleecan.Methods.Slot.HoleM50 import *\n"
    result = _redirect_shared_error_imports(
        source, "Tests", method_error_names={"S50_NoneError"}
    )
    assert result.startswith("from pyleecan.Methods.Slot.HoleM50 import *; ")
    assert "_error import S50_NoneError\n" in result


def test_wire_custom_setter():
    """The legacy storage of a wired custom setter becomes the field"""
    from pyleecan.Generator.ClassGenerator.New.modernize import (
        custom_setter_field,
        wire_custom_setter,
    )
    from pyleecan.Generator.ClassGenerator.New.source_names import name_maps

    gen_dict = name_maps().gen_dict
    assert custom_setter_field("_set_W3", "SlotW11", gen_dict) == "W3"
    assert custom_setter_field("_set_None", "SlotW11", gen_dict) is None  # Not a field
    assert custom_setter_field("_set_W0", "Segment", gen_dict) is None  # Not wired
    source = "def _set_W3(self, value):\n    self._W3 = value\n    self._W2 = 1\n"
    result = wire_custom_setter(source, "SlotW11", gen_dict)
    assert result == "def _set_W3(self, value):\n    self.W3 = value\n    self._W2 = 1\n"
