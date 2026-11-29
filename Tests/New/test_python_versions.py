"""Python 3.11 to 3.14 (Phase 2): the annotations are not evaluated before 3.14."""

import ast
from pathlib import Path

import pytest

from pyleecan.definitions import MAIN_DIR

ROOT = Path(MAIN_DIR)


@pytest.mark.parametrize(
    "package", ["Classes_pydantic", "Functions_pydantic", "GUI_pydantic", "classes_common"]
)
def test_postponed_annotations(package):
    """A module naming classes for the type checkers only (TYPE_CHECKING)
    postpones its annotations, evaluated at definition before Python 3.14"""
    found = []
    for path in (ROOT / package).rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        imports = [node for node in tree.body if isinstance(node, ast.ImportFrom)]
        if any(node.module == "__future__" for node in imports):
            continue
        # The sub-package __init__ files have no annotation
        annotated = any(
            (isinstance(node, ast.arg) and node.annotation)
            or (isinstance(node, ast.FunctionDef) and node.returns)
            or isinstance(node, ast.AnnAssign)
            for node in ast.walk(tree)
        )
        if annotated and "TYPE_CHECKING" in path.read_text(encoding="utf-8"):
            found.append(str(path.relative_to(ROOT)))
    assert not found
