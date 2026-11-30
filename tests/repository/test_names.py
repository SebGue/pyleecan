"""Folders and modules in lowercase snake_case."""

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
KEPT = re.compile(r"src/pyleecan/(gui/resources/images|Results)/")
"""Images of the GUI (Qt resource names), results of the user (ignored by git)"""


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
