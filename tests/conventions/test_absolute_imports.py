"""Phase 2 Step 2: absolute imports in the packages kept in v2."""

import ast
from pathlib import Path

from pyleecan._core.class_lookup import CLASS_PACKAGES
from pyleecan._core.class_lookup import LOOKUP
from pyleecan.definitions import MAIN_DIR
from tests.conventions.modules import package_modules

ROOT = Path(MAIN_DIR)


def test_absolute_imports():
    """No relative import, and the library imports a class from its module.

    (the short form ``from pyleecan.slot import SlotW11`` is for
    the users).
    """
    subpackages = {f"{LOOKUP.package}.{name}" for name in CLASS_PACKAGES}
    found = []
    for path in package_modules():
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom) and (
                node.level or node.module in subpackages
            ):
                found.append(f"{path.relative_to(ROOT)}:{node.lineno}")
    assert not found
