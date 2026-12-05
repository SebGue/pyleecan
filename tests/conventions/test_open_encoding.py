"""Files opened in text mode with their encoding (ruff PLW1514, a preview rule: not in pyproject.toml)."""

import subprocess
import sys

from tests.data import REPO_DIR


def test_open_encoding():
    """encoding= given to open() in text mode: the default is the code page of the system on Windows.

    "utf-8" for the files of pyleecan, "locale" for the ones of FEMM, Elmer and Motor-CAD (system code page).
    """
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "ruff",
            "check",
            "--preview",
            "--select",
            "PLW1514",
            "--output-format",
            "concise",
            "--quiet",
            "--extend-exclude",
            "src/pyleecan/_vendor",  # Edited as little as possible
            "src",
            "tools",
            "tests",
        ],
        cwd=REPO_DIR,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
