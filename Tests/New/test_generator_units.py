"""Parts of the generators tested apart from the tests of the classes.

Deleted with the generators (the other tests do not import them).
"""

import ast
from os.path import isfile, join
from pathlib import Path

import pytest

from pyleecan.Classes_pydantic._class_info import PYLEECAN_BASES, ClassInfo
from pyleecan.classes_common.class_lookup import NORMALIZATION_CLASS_NAMES
from pyleecan.definitions import DOC_DIR, MAIN_DIR
from pyleecan.Generator.ClassGenerator.New import class_generator
from pyleecan.Generator.ClassGenerator.New.class_generator import (
    _property_description,
    _property_metadata,
    _with_field_alias,
    backend_package,
    relocate_class_imports,
)
from pyleecan.Generator.ClassGenerator.New.modernize import (
    _keyword_geometry_calls,
    redirect_get_logger,
    wrap_logger_context,
)
from pyleecan.Generator.ClassGenerator.New.moved_functions import (
    HAND_WRITTEN_METHODS,
    add_moved_methods,
    all_moved_targets,
)
from pyleecan.Generator.ClassGenerator.New.run_generate_classes import subpackage_init
from pyleecan.Generator.read_fct import read_all

GEN_DICT = gen_dict = read_all(DOC_DIR)
class_dict = ClassInfo().get_dict()
COMMON_DIR = Path(MAIN_DIR) / "classes_common"


def _new_name(name):
    return NORMALIZATION_CLASS_NAMES.get(name, name)


def test_backend_package():
    assert backend_package("pydantic") == "Classes_pydantic"
    with pytest.raises(ValueError):
        backend_package("dataclass")  # Deleted in Phase 2


def test_relocate_to_backend_package():
    source = (
        "from pyleecan.Classes_new.arc1 import Arc1\n"
        "from pyleecan.Classes_new._import import import_class\n"
        "from pyleecan.Classes_new._pyleecan_model import PyleecanModel\n"
        "from pyleecan.Classes_new._error import CheckTypeError\n"
        "from pyleecan._vendor.swat_em import datamodel\n"
    )
    expected = (
        "from pyleecan.Classes_pydantic.geometry.arc1 import Arc1\n"
        "from pyleecan.Classes_pydantic._import import import_class\n"
        "from pyleecan.Classes_pydantic._pyleecan_model import PyleecanModel\n"
        "from pyleecan.classes_common.errors import CheckTypeError\n"
        "from pyleecan._vendor.swat_em import datamodel\n"  # vendored: kept
    )
    assert (
        relocate_class_imports(
            source,
            "pyleecan",
            "Classes_new",
            {"arc1": "geometry.arc1"},
            "Classes_pydantic",
        )
        == expected
    )


@pytest.mark.parametrize(
    "default, expected",
    [
        ("None", "Field(default=None, alias='_x')"),
        ("Field(default_factory=dict)", "Field(alias='_x', default_factory=dict)"),
        ("Field()", "Field(alias='_x')"),
    ],
)
def test_with_field_alias(default, expected):
    assert _with_field_alias(default, "Field", "_x") == expected


def test_keyword_calls_for_every_class():
    """Constructor calls of every generated class use keyword arguments"""
    source = (
        "from pyleecan.Classes_new.lam_slot_wind import LamSlotWind\n"
        "from pyleecan.Classes_new.segment import Segment\n"
        "lam = LamSlotWind(0.1, 0.2)\n"
        "line = Segment(0, 1)\n"
    )
    result = _keyword_geometry_calls(source, "pyleecan", GEN_DICT)
    calls = [node for node in ast.walk(ast.parse(result)) if isinstance(node, ast.Call)]
    assert len(calls) == 2
    assert all(not call.args and call.keywords for call in calls)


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


def test_hand_written_methods_added_to_the_classes():
    gen_dict = {target.class_name: {"methods": []} for _, target in all_moved_targets()}
    gen_dict.update({name: {"methods": []} for name in HAND_WRITTEN_METHODS})
    add_moved_methods(gen_dict)
    add_moved_methods(gen_dict)  # Idempotent
    for class_name, methods in HAND_WRITTEN_METHODS.items():
        assert gen_dict[class_name]["methods"] == list(methods)


def test_hand_written_methods_have_a_module():
    for class_name, methods in HAND_WRITTEN_METHODS.items():
        for method in methods:
            assert isfile(join(MAIN_DIR, "Methods_new", "slot", class_name, method + ".py"))


def test_subpackage_init():
    """Names sorted, generated name of the renamed classes"""
    source = subpackage_init("scidatatool", ["Norm_ref", "Data1D"], "pyleecan.Classes")
    assert "from pyleecan.Classes.scidatatool import Data1D" in source
    assert "    from pyleecan.Classes.scidatatool.data_1d import Data1D as Data1D\n" in source
    assert "    from pyleecan.Classes.scidatatool.norm_ref import NormRef as NormRef\n" in source
    assert '__all__ = [\n    "Data1D",\n    "NormRef",\n]\n' in source
    compile(source, "__init__.py", "exec")


def test_redirect_get_logger():
    source = (
        '"""Doc"""\n\n'
        "def comp(self, output):\n"
        "    self.get_logger().info('a')\n"
        "    output.mag.get_logger().debug('b')\n"
    )
    result = redirect_get_logger(source, "pyleecan.Methods_new.machine.Lamination")
    assert result.startswith('"""Doc"""\nfrom ....classes_common.logger_context import get_logger\n')
    assert "    get_logger(self).info('a')\n" in result
    assert "    get_logger(output.mag).debug('b')\n" in result
    assert redirect_get_logger(result, "pyleecan.Methods_new.machine.Lamination") == result
    legacy = "from ...Functions.get_logger import get_logger\n\n\ndef f(obj):\n    get_logger(obj).info('x')\n"
    result = redirect_get_logger(legacy, "pyleecan.Functions.FEMM")
    assert "from ...classes_common.logger_context import get_logger\n" in result
    assert "Functions.get_logger" not in result


def test_wrap_logger_context():
    source = (
        "def run(self):\n"
        '    """Run"""\n'
        "    # In-function import to avoid ImportError\n"
        "    from ....Classes.Output import Output\n\n"
        "    return Output()\n"
    )
    result = wrap_logger_context(source, "pyleecan.Methods_new.simulation.Simulation", "run")
    ast.parse(result)
    assert (
        "    with logger_context(self):\n"
        "        # In-function import to avoid ImportError\n"
        "        from ....Classes.Output import Output\n"
    ) in result
    assert wrap_logger_context(result, "pyleecan.Methods_new.simulation.Simulation", "run") == result


def test_field_missing_error_is_written_with_the_shared_errors(tmp_path):
    class_dir = tmp_path / "Classes_pydantic"
    class_dir.mkdir()
    (tmp_path / class_generator.COMMON_PACKAGE).mkdir()
    class_generator._write_shared_errors(str(class_dir), {})
    error_path = tmp_path / class_generator.COMMON_PACKAGE / "errors.py"
    tree = ast.parse(error_path.read_text(encoding="utf-8"))
    generated = {node.name: node for node in tree.body if isinstance(node, ast.ClassDef)}
    assert [base.id for base in generated["FieldMissingError"].bases] == ["Exception"]
    assert "FieldMissingError" in class_generator.CLASS_ERROR_NAMES


def test_same_classes_as_csv():
    assert set(class_dict) == {_new_name(name) for name in gen_dict}


@pytest.mark.parametrize("csv_dict", list(gen_dict.values()), ids=lambda c: c["name"])
def test_class_info_matches_csv(csv_dict):
    info = class_dict[_new_name(csv_dict["name"])]

    assert info["mother"] == _new_name(csv_dict["mother"])
    assert info["package"] == csv_dict["package"]
    assert info["daughters"] == sorted(_new_name(n) for n in csv_dict["daughters"])
    assert issubclass(info["class"], PYLEECAN_BASES)
    # Every CSV method is a method of the dataclass (inlined helpers may be added)
    assert {m.split(".")[-1] for m in csv_dict["methods"]} <= set(info["methods"])
    # Own properties come first, in CSV order with the "_" ones at the end
    csv_names = [prop["name"] for prop in csv_dict["properties"]]
    own_names = [name for name in csv_names if not name.startswith("_")] + [
        name for name in csv_names if name.startswith("_")
    ]
    assert [p["name"] for p in info["properties"][: len(own_names)]] == own_names
    for prop in csv_dict["properties"]:
        result = info["prop_dict"][prop["name"]]
        expected = _property_metadata(prop)
        assert result["desc"] == _property_description(prop)
        assert result["unit"] == expected.get("unit", "")
        assert result["min"] == expected.get("min")
        assert result["max"] == expected.get("max")


def test_empty_metadata_is_not_generated():
    prop = {"name": "x", "type": "float", "value": 0, "desc": "", "unit": ""}
    prop.update({"min": "", "max": "", "as_dict": "", "size": ""})
    assert _property_metadata(prop) == {}
    prop.update({"desc": "Not stored", "unit": "-"})
    assert _property_metadata(prop) == {}
    prop.update({"unit": "m", "min": "0", "max": "6.29"})
    assert _property_metadata(prop) == {"unit": "m", "min": 0, "max": 6.29}
