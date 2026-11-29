"""Tests for normalizing os imports in generated classes."""

import ast
import os

import pytest

from pyleecan.Generator.ClassGenerator.New.class_generator import _normalize_method_package_imports
from pyleecan.Generator.ClassGenerator.New.modernize import _apply_os_import_style


def test_os_imports_and_references():
    source = (
        "import os as operating_system\n"
        "from os import remove as delete\n"
        "from os.path import join as combine, isdir\n"
        "def make(path=combine('a', 'b')):\n"
        "    return operating_system, delete, combine, isdir, path\n"
        "def shadow(combine):\n"
        "    return combine\n"
    )
    transformed = _apply_os_import_style(source)
    assert transformed.count("import os") == 1
    assert "os.path.join('a', 'b')" in transformed
    namespace = {}
    exec(transformed, namespace)
    assert namespace["make"]() == (
        os,
        os.remove,
        os.path.join,
        os.path.isdir,
        os.path.join("a", "b"),
    )
    assert namespace["shadow"]("value") == "value"


def test_os_guarded_import_stays_local():
    source = (
        "def get_join():\n"
        "    try:\n"
        "        from os.path import join\n"
        "    except ImportError:\n"
        "        return None\n"
        "    return join\n"
    )
    transformed = _apply_os_import_style(source)
    assert transformed.startswith("def get_join():")
    assert "        import os" in transformed
    namespace = {}
    exec(transformed, namespace)
    assert namespace["get_join"]() is os.path.join


@pytest.mark.parametrize(
    "source",
    [
        "from os.path import join\ndef f(os):\n    return join, os\n",
        "from os.path import join\nos = 1\ndef f():\n    return join, os\n",
        "from os.path import join\njoin = 1\ndef f():\n    return join\n",
        "from os import *\ndef f():\n    return getcwd\n",
        "import sys as os\nfrom os.path import join\ndef f():\n    return join, os\n",
        "from os.path import join\nf = lambda join: join\n",
        "from os.path import join\ndef f():\n    return [join for join in ()]\n",
        "from os.path import join\nclass A:\n    join = 1\n    value = join\n",
        "from .os import path\ndef f():\n    return path\n",
        "import os.path as path\ndef f():\n    return path.join('a', 'b')\n",
        "from os.path import join; result = join('a', 'b')\n",
    ],
)
def test_os_alias_conflicts_are_left_unchanged(source):
    assert _apply_os_import_style(source) == source


def test_os_method_imports_normalized_before_conflict_checks():
    method, imports = _normalize_method_package_imports(
        "def make(self):\n    return combine('a', 'b')\n",
        [ast.parse("from os.path import join as combine").body[0]],
        "os",
        "os",
    )
    assert [ast.unparse(node) for node in imports] == ["import os"]
    assert "return os.path.join('a', 'b')" in method
