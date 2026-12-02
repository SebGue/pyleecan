"""Paths of the tests: input data, modules."""

import logging
from pathlib import Path

from pyleecan.definitions import MAIN_DIR

TEST_DIR = Path(__file__).resolve().parent.as_posix()
"""Folder of the tests"""
REPO_DIR = Path(TEST_DIR).parent
"""Root of the repository (src, tests, tools)"""
TEST_DATA_DIR = (Path(TEST_DIR) / "data").as_posix()
logger = logging.getLogger("logtest")

OTHER_FOLDERS = {"_vendor", "library"}
"""Folders of the package without code to check"""


def package_modules():
    """Modules of the pyleecan sub-packages (vendored code excluded)."""
    root = Path(MAIN_DIR)
    return [
        path
        for path in sorted(root.glob("*/**/*.py"))
        if path.relative_to(root).parts[0] not in OTHER_FOLDERS
    ]
