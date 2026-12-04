"""Folders and modules in lowercase snake_case, names of the files."""

import ast
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
KEPT = re.compile(r"src/pyleecan/gui/resources/images/")
"""Images of the GUI (Qt resource names)"""


def tracked_files():
    command = ["git", "ls-files", "src", "tests", "docs", "tutorials", "tools"]
    result = subprocess.run(
        command, check=False, cwd=ROOT, capture_output=True, text=True
    )
    if result.returncode:
        pytest.skip("not a git repository")
    return [path for path in result.stdout.splitlines() if not KEPT.match(path)]


def test_folders_lowercase():
    folders = {str(Path(path).parent.as_posix()) for path in tracked_files()}
    assert sorted(folder for folder in folders if folder != folder.lower()) == []


def test_modules_lowercase():
    modules = [path for path in tracked_files() if path.endswith(".py")]
    assert [path for path in modules if path != path.lower()] == []


def test_names_unique_without_case():
    paths = [path.lower() for path in tracked_files()]
    assert len(paths) == len(set(paths))


def test_names_of_the_data_files():
    """Same capitals as the files (Windows does not mind, Linux does)."""
    data = [path for path in tracked_files() if "/data/" in path or "/library/" in path]
    names = {path.rpartition("/")[2].lower(): path.rpartition("/")[2] for path in data}
    # Machines named without extension
    for path in data:
        stem, _, extension = path.rpartition("/")[2].rpartition(".")
        if (
            "data/machine/" in path or "library/machine/" in path
        ) and extension == "json":
            names.setdefault(stem.lower(), stem)
    wrong = []
    for path in tracked_files():
        if not path.endswith(".py") or "/_vendor/" in path:
            continue
        tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not (isinstance(node, ast.Constant) and isinstance(node.value, str)):
                continue
            name = node.value.replace("\\", "/").rpartition("/")[2]
            real = names.get(name.lower())
            if real and real != name:
                wrong.append(f"{path}:{node.lineno} {name} ({real})")
    # File written by Elmer, not the one of the tests
    assert [line for line in wrong if "mag_elmer.py" not in line] == []
