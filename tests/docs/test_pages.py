"""Pages of the documentation (docs/): the Python blocks of each page run, in order."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

from tests.data import REPO_DIR

DOCS = Path(REPO_DIR) / "docs"
"""Folder of the documentation"""
NOT_PAGES = {"v2", "_build", "_templates", "api"}
"""Folders of docs/ which are not pages written by hand"""
BLOCK = re.compile(r"^```python\n(.*?)^```", re.MULTILINE | re.DOTALL)
"""Python block of a Markdown page"""


def page_code(path):
    """Python blocks of a page, one after the other."""
    return "\n".join(BLOCK.findall(path.read_text(encoding="utf-8")))


def pages():
    """Pages with Python blocks; FEMM marker on the ones running a simulation with it."""
    for path in sorted(DOCS.rglob("*.md")):
        name = path.relative_to(DOCS).as_posix()
        code = page_code(path)
        if not code or NOT_PAGES & set(path.relative_to(DOCS).parts):
            continue
        is_femm = "MagFEMM" in code and ".run()" in code
        yield pytest.param(path, marks=[pytest.mark.femm] if is_femm else [], id=name)


@pytest.mark.parametrize("path", list(pages()))
def test_page(path, tmp_path):
    """The code of the page runs in a new interpreter (as a reader would), in a temporary folder."""
    result = subprocess.run(
        [sys.executable, "-c", page_code(path)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=900,
    )
    assert result.returncode == 0, result.stderr[-3000:]


def test_page_code(tmp_path):
    """The Python blocks are found, the other ones are not."""
    page = tmp_path / "page.md"
    page.write_text(
        "# Title\n\n```python\na = 1\n```\n\n```\nshell\n```\n\n```python\nb = a\n```\n"
    )
    assert page_code(page) == "a = 1\n\nb = a\n"
