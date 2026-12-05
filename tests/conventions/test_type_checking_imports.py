"""The `if TYPE_CHECKING:` blocks do not import again a name imported at run time."""

import ast

import pytest

from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules


def bound(alias):
    """Name given by an import."""
    return alias.asname or alias.name.split(".")[0]


def duplicates(tree):
    """(line, name) of the TYPE_CHECKING imports of a name already imported at run time."""
    runtime = {
        bound(alias)
        for node in tree.body
        if isinstance(node, (ast.Import, ast.ImportFrom))
        for alias in node.names
    }
    for block in tree.body:
        test = getattr(block, "test", None)
        if not (
            isinstance(block, ast.If) and getattr(test, "id", "") == "TYPE_CHECKING"
        ):
            continue
        for node in block.body:
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                for alias in node.names:
                    if bound(alias) in runtime:
                        yield node.lineno, bound(alias)


@pytest.mark.parametrize(
    "path",
    [
        pytest.param(path, id=path.relative_to(MAIN_DIR).as_posix())
        for path in package_modules()
        if not path.name.startswith("ui_")
    ],
)
def test_no_duplicate(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    assert list(duplicates(tree)) == []


def test_found():
    code = """
from typing import TYPE_CHECKING, Any
from a import B

if TYPE_CHECKING:
    from a import B
    from c import D
    from typing import Any
"""
    assert list(duplicates(ast.parse(code))) == [(6, "B"), (8, "Any")]
