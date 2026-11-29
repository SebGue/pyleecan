"""Vendored code (pyleecan._vendor): self-contained, one copy."""

import ast
import subprocess
import sys
from pathlib import Path

import pytest

from pyleecan.definitions import MAIN_DIR

ROOT = Path(MAIN_DIR)
VENDOR = ROOT / "_vendor"
MODULES = sorted(VENDOR.rglob("*.py"))


@pytest.mark.parametrize("path", MODULES, ids=lambda path: path.stem)
def test_self_contained(path):
    """A vendored package only imports its own modules and external packages"""
    depth = len(path.relative_to(VENDOR).parts) - 1  # Parents inside _vendor
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom):
            assert node.level <= depth, ast.unparse(node)
            assert not (node.module or "").startswith("pyleecan")
        elif isinstance(node, ast.Import):
            assert not any(alias.name.startswith("pyleecan") for alias in node.names)


@pytest.mark.parametrize("package", ["smoot", "swat_em"])
def test_license(package):
    assert (VENDOR / package / "LICENSE").is_file()
    assert package in (VENDOR / "VENDORED.md").read_text(encoding="utf-8")


def test_one_copy():
    """The new packages hold no vendored code, and import the vendored one"""
    packages = (
        "Classes_new",
        "Classes_pydantic",
        "Functions_new",
        "Functions_pydantic",
        "GUI_new",
        "GUI_pydantic",
        "Methods_new",
    )
    for package in packages:
        for name in ("_smoot", "_swat_em"):
            assert not (ROOT / package / name).exists()
        for path in (ROOT / package).rglob("*.py"):
            source = path.read_text(encoding="utf-8")
            assert "._swat_em" not in source, path
            assert "._smoot" not in source, path


def test_no_qt():
    """The winding model does not load Qt (only the swat_em plots do)"""
    code = (
        "import sys; from pyleecan._vendor.swat_em import datamodel; "
        "from pyleecan._vendor.swat_em.config import config; "
        "assert 'PySide6' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_winding():
    """The vendored swat_em gives the winding of a 12 slots / 10 poles machine"""
    from pyleecan._vendor.swat_em import datamodel

    winding = datamodel()
    winding.genwdg(Q=12, P=10, m=3, layers=2, turns=1)
    assert winding.get_num_slots() == 12
    assert float(winding.get_fundamental_windingfactor()[0]) == pytest.approx(
        0.933, abs=1e-3
    )
