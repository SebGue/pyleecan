"""No `needed(value, name)` and no `needed_*` methods: the types say which fields are always set, a method checks
the others explicitly and says what to do (docs/v2/needed.md).
"""

import ast

import pytest

from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules

ALLOWED = {"needed_fields", "needed_insulation"}
"""Class methods of the GUI pages (fields asked by a page), not getters of a field"""


def uses(tree):
    """(line, name) of the calls of needed and of the needed_* functions and methods."""
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            name = node.name
        elif isinstance(node, ast.Call):
            func = node.func
            name = getattr(func, "id", None) or getattr(func, "attr", None)
        elif isinstance(node, ast.ImportFrom):
            for alias in node.names:
                if alias.name == "needed":
                    yield node.lineno, "needed"
            continue
        else:
            continue
        if name is not None and name not in ALLOWED:
            if name == "needed" or name.startswith("needed_"):
                yield node.lineno, name


@pytest.mark.parametrize(
    "path",
    [
        pytest.param(path, id=path.relative_to(MAIN_DIR).as_posix())
        for path in package_modules()
        if not path.name.startswith("ui_")
    ],
)
def test_no_needed(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assert list(uses(tree)) == []


def test_found():
    code = """
from pyleecan._core.check import needed

def needed_slot(self):
    return needed(self.slot, "slot")

x = lam.needed_slot()
y = Page.needed_fields()
"""
    assert sorted(uses(ast.parse(code))) == [
        (2, "needed"),
        (4, "needed_slot"),
        (5, "needed"),
        (7, "needed_slot"),
    ]
