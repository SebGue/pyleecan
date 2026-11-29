"""Regression coverage for experimental class-valued defaults."""

from copy import deepcopy

import pytest

from pyleecan.definitions import DOC_DIR
from pyleecan.Generator.ClassGenerator.New import class_generator
from pyleecan.Generator.read_fct import read_all




def test_object_default_metadata_and_docs():
    generation = read_all(DOC_DIR)
    output = deepcopy(generation["Output"])
    geo = next(prop for prop in output["properties"] if prop["name"] == "geo")
    default = class_generator._field_default(geo, gen_dict=generation)
    assert "default_factory=lambda: import_class('OutGeo')()" in default
    assert "Default: OutGeo()" in class_generator._class_docstring(output, generation)

    optional = next(
        prop
        for prop in generation["Simulation"]["properties"]
        if prop["name"] == "var_simu"
    )
    default = class_generator._field_default(optional, gen_dict=generation)
    assert default == "None"


@pytest.mark.parametrize(
    ("type_name", "factory", "display"),
    [
        ("[_FEMMHandler]", "list", "[]"),
        ("[Hole]", "list", "[]"),
        ("{Solution}", "dict", "{}"),
        ("{[Solution]}", "dict", "{}"),
    ],
)
def test_typed_container_defaults(type_name, factory, display):
    prop = {"type": type_name, "value": ""}
    assert class_generator._field_default(prop) == f"Field(default_factory={factory})"
    assert class_generator._display_default(prop) == display
    prop["value"] = -1
    assert class_generator._field_default(prop) == f"Field(default_factory={factory})"
    assert class_generator._display_default(prop) == display
    for value in (None, "None"):
        prop["value"] = value
        assert class_generator._field_default(prop) == "None"
        assert class_generator._display_default(prop) == "None"


def test_parent_mapping_includes_owners_of_child_types():
    generation = read_all(DOC_DIR)
    mapping = class_generator.parent_type_mapping(generation)
    assert ("mat_magnetics", "MatMagnetics") in mapping[("import_", "Import")]




@pytest.mark.parametrize(
    ("extra", "expected"),
    [
        ("", "Alias()"),
        ("Alias = other\n", "import_class('Mesh')()"),
        ("from another import Alias\n", "import_class('Mesh')()"),
        ("if flag:\n    Alias = other\n", "import_class('Mesh')()"),
        ("from another import *\n", "import_class('Mesh')()"),
    ],
)
def test_static_factory_respects_module_bindings(extra, expected):
    source = (
        "from pyleecan.Classes_new.mesh import Mesh as Alias\n"
        + extra
        + "class Example:\n"
        "    mesh: object = field(default_factory=lambda: import_class('Mesh')())\n"
    )
    result = class_generator._use_static_default_factories(
        source, "pyleecan", {"Mesh": {}}, "Example"
    )
    assert f"default_factory=lambda: {expected}" in result


def test_factory_without_static_import_stays_dynamic():
    source = (
        "class Example:\n"
        "    mesh: object = field(default_factory=lambda: import_class('Mesh')())\n"
    )
    assert (
        class_generator._use_static_default_factories(
            source, "pyleecan", {"Mesh": {}}, "Example"
        )
        == source
    )


def test_static_factory_handles_renamed_classes():
    source = (
        "from pyleecan.Classes_new.norm_ref import NormRef\n"
        "class Example:\n"
        "    norm: object = field(default_factory=lambda: import_class('Norm_ref')())\n"
    )
    result = class_generator._use_static_default_factories(
        source, "pyleecan", {"Norm_ref": {}}, "Example"
    )
    assert "default_factory=lambda: NormRef()" in result
