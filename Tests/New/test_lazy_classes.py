"""Lazy access to the classes of a sub-package (from ...slot import SlotW11)."""

import subprocess
import sys
from importlib import import_module

import pytest

from pyleecan.classes_common.class_lookup import (
    NORMALIZATION_CLASS_NAMES,
    class_module_name,
)
from pyleecan.definitions import DOC_DIR
from pyleecan.Generator.ClassGenerator.New.class_generator import class_subpackage
from pyleecan.Generator.ClassGenerator.New.run_generate_classes import subpackage_init
from pyleecan.Generator.read_fct import read_all

GEN_DICT = read_all(DOC_DIR)
PACKAGES = ("pyleecan.Classes_pydantic",)


@pytest.mark.parametrize("package", PACKAGES)
@pytest.mark.parametrize("class_name", sorted(GEN_DICT))
def test_class_of_subpackage(package, class_name):
    """Every class is given by its sub-package, and is the class of its module"""
    subpackage = import_module(f"{package}.{class_subpackage(class_name, GEN_DICT)}")
    name = NORMALIZATION_CLASS_NAMES.get(class_name, class_name)
    module = import_module(f"{subpackage.__name__}.{class_module_name(name)}")
    assert getattr(subpackage, name) is getattr(module, name)
    assert name in subpackage.__all__
    assert name in dir(subpackage)


@pytest.mark.parametrize("package", PACKAGES)
def test_unknown_class(package):
    slot = import_module(f"{package}.slot")
    with pytest.raises(AttributeError, match="no attribute 'SlotX'"):
        slot.SlotX
    with pytest.raises(ImportError, match="SlotX"):
        exec(f"from {package}.slot import SlotX")


@pytest.mark.parametrize("package", PACKAGES)
def test_import_is_lazy(package):
    """Importing a sub-package imports no class; a class can be the first import"""
    code = f"""
import sys
import {package}.slot as slot
prefix = "{package}.slot."
assert not [name for name in sys.modules if name.startswith(prefix)]
from {package}.slot import SlotW11
assert prefix + "slot_w11" in sys.modules
assert prefix + "slot_w26" not in sys.modules
assert SlotW11.__module__ == prefix + "slot_w11"
assert "SlotW11" in vars(slot)
"""
    subprocess.run([sys.executable, "-c", code], check=True)


def test_subpackage_init():
    """Names sorted, generated name of the renamed classes"""
    source = subpackage_init("scidatatool", ["Norm_ref", "Data1D"], "pyleecan.Classes")
    assert "from pyleecan.Classes.scidatatool import Data1D" in source
    assert "    from pyleecan.Classes.scidatatool.data_1d import Data1D as Data1D\n" in source
    assert "    from pyleecan.Classes.scidatatool.norm_ref import NormRef as NormRef\n" in source
    assert '__all__ = [\n    "Data1D",\n    "NormRef",\n]\n' in source
    compile(source, "__init__.py", "exec")
