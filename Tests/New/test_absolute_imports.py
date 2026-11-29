"""Phase 2 Step 2: absolute imports in the packages kept in v2."""

import ast
from pathlib import Path

import pytest

from pyleecan.definitions import MAIN_DIR

ROOT = Path(MAIN_DIR)


@pytest.mark.parametrize(
    "package", ["Classes_pydantic", "Functions_pydantic", "GUI_pydantic", "classes_common"]
)
def test_absolute_imports(package):
    """No relative import, and the library imports a class from its module

    (the short form ``from pyleecan.Classes_pydantic.slot import SlotW11`` is for
    the users).
    """
    subpackages = {
        f"pyleecan.Classes_pydantic.{path.name}"
        for path in (ROOT / "Classes_pydantic").iterdir()
        if path.is_dir() and not path.name.startswith("_")
    }
    found = []
    for path in (ROOT / package).rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom) and (
                node.level or node.module in subpackages
            ):
                found.append(f"{path.relative_to(ROOT)}:{node.lineno}")
    assert not found
