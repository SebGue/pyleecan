"""Modules of the package checked by the conventions."""

from pathlib import Path

from pyleecan.definitions import MAIN_DIR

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
