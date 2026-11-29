"""Tests for dynamic class imports in generated code."""

import ast
import os
import sys
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest

from pyleecan.Classes.Magnetics import Magnetics
from pyleecan.definitions import DOC_DIR
from pyleecan.Functions.Load.import_class import import_class
from pyleecan.Generator.ClassGenerator.New.class_generator import (
    _apply_import_style,
    _remove_redundant_experimental_class_imports,
    _redirect_experimental_loader_imports,
    _rename_experimental_normalizations,
    _replace_dynamic_class_imports,
    _static_local_class_imports,
    generate_class,
)
from pyleecan.Generator.read_fct import read_all


@pytest.mark.parametrize(
    "style,source,expected",
    [
        (
            "relative",
            "from pyleecan.Classes_new._import import import_class; "
            "from pyleecan.Functions.Load.retrocompatibility import helper  # keep\n",
            "from ._import import import_class; "
            "from ..Functions.Load.retrocompatibility import helper  # keep\n",
        ),
        (
            "absolute",
            "from ._import import import_class; "
            "from ..Functions.Load.retrocompatibility import helper  # keep\n",
            "from pyleecan.Classes_new._import import import_class; "
            "from pyleecan.Functions.Load.retrocompatibility import helper  # keep\n",
        ),
    ],
)
def test_import_style_rewrites_multiple_imports_on_same_line(style, source, expected):
    assert _apply_import_style(source, "pyleecan", style, "Classes_new") == expected


@pytest.mark.parametrize(
    "expression",
    [
        'module = __import__("pyleecan.Classes.Magnetics", fromlist=["Magnetics"])\n'
        "    cls = module.Magnetics",
        'module = __import__(PACKAGE_NAME + ".Classes.Magnetics", fromlist=["Magnetics"])\n'
        '    cls = getattr(module, "Magnetics")',
        'name = "Magnetics"\n'
        '    module = __import__("pyleecan.Classes." + name, fromlist=[name])\n'
        "    cls = getattr(module, name)",
    ],
)
def test_recognized_imports_return_the_class(expression):
    source = "def method():\n    " + expression + "\n    return cls\n"
    result, changed = _replace_dynamic_class_imports(source, "pyleecan")
    assert changed
    assert "__import__" not in result
    namespace = {"_pyleecan_import_class": import_class, "PACKAGE_NAME": "pyleecan"}
    exec(result, namespace)
    assert namespace["method"]() is Magnetics




def test_static_local_class_imports_replace_known_class_loads():
    source = (
        "from pyleecan.Classes_new._import import import_class\n"
        "def method(name):\n"
        "    MeshMat = import_class('MeshMat')\n"
        "    Vector = import_class('NormVector', 'normalizations')\n"
        "    Self = import_class('Arc')\n"
        "    return MeshMat, Vector, Self, import_class(name)\n"
    )
    result = _static_local_class_imports(
        source, "pyleecan", {"MeshMat": {}, "Norm_vector": {}, "Arc": {}}, "Arc"
    )
    assert "    from pyleecan.Classes_new.mesh_mat import MeshMat\n" in result
    assert (
        "    from pyleecan.Classes_new.norm_vector import NormVector as Vector\n"
        in result
    )
    # The class of the generated module is a module global
    assert "    Self = Arc\n" in result
    # import_class is kept for the class names only known at runtime
    assert "from pyleecan.Classes_new._import import import_class\n" in result
    assert "import_class(name)" in result
    ast.parse(result)


def test_static_local_class_imports_are_grouped_at_method_top():
    # The loads in a block (if/else...) may be conditional: they stay in place
    source = (
        "from pyleecan.Classes_new._import import import_class\n"
        "def method(x):\n"
        '    """Doc"""\n'
        "    from numpy import pi\n"
        "\n"
        "    # Dynamic import to avoid loop\n"
        "    Arc1 = import_class('Arc1')\n"
        "    Arc2 = import_class('Arc2')\n"
        "\n"
        "    # Compute\n"
        "    y = x * pi\n"
        "    if y:\n"
        "        MeshMat = import_class('MeshMat')\n"
        "    else:\n"
        "        MeshMat = import_class('Arc2')\n"
        "    def inner():\n"
        "        # Dynamic import to avoid loop\n"
        "        Arc1 = import_class('Arc1')\n"
        "\n"
        "        return Arc1\n"
        "    return MeshMat, inner\n"
    )
    result = _static_local_class_imports(
        source, "pyleecan", {"MeshMat": {}, "Arc1": {}, "Arc2": {}}, "Arc"
    )
    assert result == (
        "def method(x):\n"
        '    """Doc"""\n'
        "    from numpy import pi\n"
        "    from pyleecan.Classes_new.arc1 import Arc1\n"
        "    from pyleecan.Classes_new.arc2 import Arc2\n"
        "\n"
        "\n"
        "    # Compute\n"
        "    y = x * pi\n"
        "    if y:\n"
        "        from pyleecan.Classes_new.mesh_mat import MeshMat\n"
        "    else:\n"
        "        from pyleecan.Classes_new.arc2 import Arc2 as MeshMat\n"
        "    def inner():\n"
        "        from pyleecan.Classes_new.arc1 import Arc1\n"
        "\n"
        "\n"
        "        return Arc1\n"
        "    return MeshMat, inner\n"
    )


def test_static_local_class_imports_remove_unused_loader():
    source = (
        "from pyleecan.Classes_new._import import import_class\n"
        "def method():\n"
        "    Arc1 = import_class('Arc1')\n"
        "    return Arc1\n"
        "Arc1 = import_class('Arc1')\n"
    )
    result = _static_local_class_imports(source, "pyleecan", {"Arc1": {}}, "Arc")
    # Module level loads are not methods: they are kept with the loader import
    assert "from pyleecan.Classes_new._import import import_class\n" in result
    assert "    from pyleecan.Classes_new.arc1 import Arc1\n" in result
    method_only = source.rsplit("Arc1 = import_class('Arc1')\n", 1)[0]
    result = _static_local_class_imports(method_only, "pyleecan", {"Arc1": {}}, "Arc")
    assert "import_class" not in result
    assert "    from pyleecan.Classes_new.arc1 import Arc1\n" in result


@pytest.mark.parametrize(
    "source, expected",
    [
        (
            "_pyleecan_import_class(PACKAGE_NAME + '.Classes', 'Arc1')",
            "import_class('Arc1')",
        ),
        (
            "_pyleecan_import_class('pyleecan.Classes', name, 'axis')",
            "import_class(name, 'axis')",
        ),
    ],
)
def test_experimental_loader_simplifies_legacy_calls(source, expected):
    transformed = _redirect_experimental_loader_imports(
        "from pyleecan.Functions.load import import_class as _pyleecan_import_class\n"
        f"def method(name):\n    return {source}\n",
        "pyleecan",
    )
    assert "from pyleecan.Classes_new._import import import_class\n" in transformed
    assert expected in transformed


def test_experimental_loader_preserves_alias_when_plain_name_conflicts():
    source = (
        "from pyleecan.Functions.load import import_class as loader\n"
        "def method(import_class):\n"
        "    return loader('pyleecan.Classes', 'Arc1'), import_class\n"
    )
    transformed = _redirect_experimental_loader_imports(source, "pyleecan")
    assert (
        "from pyleecan.Classes_new._import import import_class as loader" in transformed
    )
    assert "return loader('Arc1'), import_class" in transformed




@pytest.mark.parametrize(
    "body",
    [
        'module = __import__("os.path", fromlist=["join"])\n    cls = module.join',
        'module = __import__("pyleecan.Classes.Magnetics", fromlist=["Magnetics"])\n'
        "    cls = module.Magnetics\n    return module",
        'module = __import__("pyleecan.Classes.Magnetics", fromlist=["Magnetics"])\n'
        "    cls = module.Magnetics\n    getattr = lambda *args: None",
        'module = __import__("pyleecan.Classes.Magnetics", fromlist=["Magnetics"]) # comment\n'
        "    cls = module.Magnetics",
    ],
)
def test_unrecognized_or_unsafe_import_is_unchanged(body):
    source = "def method():\n    " + body + "\n"
    assert _replace_dynamic_class_imports(source, "pyleecan") == (source, False)


def test_redundant_dynamic_loads_reuse_experimental_header():
    source = (
        "from pyleecan.Classes_new.norm_vector import Norm_vector\n"
        "from pyleecan.Functions.Load.import_class import import_class\n"
        "class Sample:\n"
        "    def method(self, operation):\n"
        '        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n'
        "        Norm_vector = module.Norm_vector\n"
        "        result = Norm_vector\n"
        "        if operation:\n"
        "            module = operation\n"
        "            result = module.value\n"
        "        return result\n"
        "    def helper(self):\n"
        '        other = import_class("pyleecan.Classes", "Norm_vector")\n'
        "        return other\n"
    )
    transformed = _remove_redundant_experimental_class_imports(
        source, "pyleecan", {"Norm_vector": {}}
    )
    assert "__import__" not in transformed
    assert "other = Norm_vector" in transformed
    method_class = next(
        node for node in ast.parse(transformed).body if isinstance(node, ast.ClassDef)
    )
    namespace = {"Norm_vector": object()}
    exec(  # noqa: S102
        compile(
            ast.fix_missing_locations(ast.Module(body=[method_class], type_ignores=[])),
            "<test>",
            "exec",
        ),
        namespace,
    )
    instance = namespace["Sample"]()
    assert instance.method(None) is namespace["Norm_vector"]
    assert instance.method(SimpleNamespace(value=42)) == 42
    assert instance.helper() is namespace["Norm_vector"]


@pytest.mark.parametrize(
    "body",
    [
        (
            '        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n'
            "        Norm_vector = module.Norm_vector\n"
            "        return module\n"
        ),
        (
            '        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n'
            "        Norm_vector = module.Norm_vector\n"
            "        Norm_vector = None\n"
        ),
        (
            '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector")\n'
            "        return Norm_vector\n"
            "        Norm_vector = None\n"
        ),
        (
            '        Norm_vector = import_class("pyleecan.Classes", name)\n'
            "        return Norm_vector\n"
        ),
        (
            '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector")  # keep\n'
            "        return Norm_vector\n"
        ),
        '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector"); return Norm_vector\n',
        (
            '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector")\n'
            "        import_class = None\n"
        ),
        (
            "        print(Norm_vector)\n"
            '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector")\n'
        ),
        (
            "        if name:\n"
            '            Norm_vector = import_class("pyleecan.Classes", "Norm_vector")\n'
            "        return Norm_vector\n"
        ),
    ],
)
def test_redundant_dynamic_load_unsafe_cases_unchanged(body):
    source = (
        "from pyleecan.Classes_new.norm_vector import Norm_vector\n"
        "from pyleecan.Functions.Load.import_class import import_class\n"
        "class Sample:\n"
        "    def method(self, name=None):\n" + body
    )
    assert (
        _remove_redundant_experimental_class_imports(
            source, "pyleecan", {"Norm_vector": {}}
        )
        == source
    )


def test_redundant_dynamic_load_with_conditional_header_conflict_is_unchanged():
    source = (
        "from pyleecan.Classes_new.norm_vector import Norm_vector\n"
        "from pyleecan.Functions.Load.import_class import import_class\n"
        "if condition:\n"
        "    from other import Norm_vector\n"
        "class Sample:\n"
        "    def method(self):\n"
        '        Norm_vector = import_class("pyleecan.Classes", "Norm_vector")\n'
        "        return Norm_vector\n"
    )
    assert (
        _remove_redundant_experimental_class_imports(
            source, "pyleecan", {"Norm_vector": {}}
        )
        == source
    )


def test_dynamic_load_without_header_binding_is_unchanged():
    source = (
        "class Sample:\n"
        "    def method(self):\n"
        '        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n'
        "        Norm_vector = module.Norm_vector\n"
        "        return Norm_vector\n"
    )
    assert (
        _remove_redundant_experimental_class_imports(
            source, "pyleecan", {"Norm_vector": {}}
        )
        == source
    )


def test_normalization_alias_and_unshadowed_dynamic_imports():
    source = (
        "from pyleecan.Classes_new.norm_ref import Norm_ref as Reference\n"
        "class Sample:\n"
        "    def method(self):\n"
        '        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n'
        "        Norm_vector = module.Norm_vector\n"
        "        return Reference, Norm_vector\n"
    )
    transformed = _rename_experimental_normalizations(source, "pyleecan")
    assert (
        "from pyleecan.Classes_new.norm_ref import NormRef as Reference" in transformed
    )
    assert "'pyleecan.Classes_new.norm_vector'" in transformed
    assert "NormVector = module.NormVector" in transformed
    assert "return Reference, NormVector" in transformed


@pytest.mark.parametrize(
    "source",
    [
        "def method(Norm_vector):\n    return Norm_vector\n",
        "def method():\n    global Norm_vector\n",
        "from other import Norm_vector\ndef method():\n    return Norm_vector\n",
        "def method():\n    Norm_vector = NormVector\n",
        'def method():\n    return __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])\n',
    ],
)
def test_normalization_rename_rejects_conflicting_bindings(source):
    with pytest.raises(ValueError, match="normalization"):
        _rename_experimental_normalizations(source, "pyleecan")








@pytest.mark.parametrize("reason", ["missing file", "missing function"])
def test_missing_method_warns_and_is_omitted(tmp_path, monkeypatch, reason):
    monkeypatch.setenv(
        "PATH",
        str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", ""),
    )
    gen_dict = read_all(DOC_DIR)
    gen_dict["Magnetics"] = deepcopy(gen_dict["Magnetics"])
    gen_dict["Magnetics"]["methods"] = ["comp_axes"]
    output = tmp_path / "Classes"
    output.mkdir()
    if reason == "missing function":
        methods = tmp_path / "Methods" / "Simulation" / "Magnetics"
        methods.mkdir(parents=True)
        (methods / "comp_axes.py").write_text(
            "def other():\n    pass\n", encoding="utf-8"
        )
    expected = (
        "method source file is missing"
        if reason == "missing file"
        else "method function is missing"
    )
    with pytest.warns(UserWarning, match=f"Magnetics.comp_axes: {expected}"):
        path = generate_class(
            gen_dict,
            "Magnetics",
            str(output),
            class_import_graph={},
            shared_error_definitions={},
        )
    source = Path(path).read_text(encoding="utf-8")
    assert f"# comp_axes: {expected}; omitted" in source
    assert "Methods.Simulation.Magnetics.comp_axes import" not in source
    assert "comp_axes = comp_axes" not in source
    compile(source, str(path), "exec")
