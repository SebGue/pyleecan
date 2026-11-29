"""No undefined name in the kept packages (ruff F821)."""

import subprocess
import sys
from pathlib import Path

import pytest

from pyleecan.definitions import MAIN_DIR

ROOT = Path(MAIN_DIR)

KNOWN = {
    ("eec_pmsm.py", "comp_BEMF_harmonics"),  # Developer branch (is_test)
    ("segment.py", "Arc"),  # String of a cast, for the type checkers
    ("fpgn_tri.py", "quadpy"),  # Unreachable (NotImplementedError before)
}


@pytest.mark.parametrize(
    "package", ["Classes_pydantic", "Functions_pydantic", "GUI_pydantic", "classes_common"]
)
def test_undefined_names(package):
    files = [str(path) for path in (ROOT / package).rglob("*.py")]
    found = set()
    for start in range(0, len(files), 100):  # Windows command line length
        result = subprocess.run(
            [sys.executable, "-m", "ruff", "check", "--isolated", "--select", "F821"]
            + ["--no-cache", "--output-format", "concise", *files[start : start + 100]],
            capture_output=True,
            text=True,
        )
        for line in result.stdout.splitlines():
            if "F821" in line:
                name = line.split("`")[1]
                found.add((Path(line.split(".py:")[0] + ".py").name, name))
    assert found <= KNOWN, found - KNOWN
