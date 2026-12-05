"""VS Code workspace of a folder with the folder of the user of pyleecan (``pyleecan workspace``).

VS Code expands no variable (``${env:APPDATA}``, ``${userHome}``, ``~``) in the folders of a workspace: the path of
the user folder differs by system and by user, so the file is written on each computer, not committed.
"""

import argparse
import json
from pathlib import Path

from pyleecan._core.config import paths
from pyleecan._core.config.user_files import init_user_dir

USER_FOLDER_NAME: str = "pyleecan user data"
"""Name of the user folder in the Explorer of VS Code"""


def main(argv: list[str] | None = None) -> int:
    """Command ``pyleecan workspace [folder] [--force]``; 0 when written, 1 when the file exists."""
    parser = argparse.ArgumentParser(
        prog="pyleecan workspace",
        description="Write <folder>/<folder name>.code-workspace: the folder (project or clone of pyleecan) "
        "and the folder of the user of pyleecan (results, configuration, log).",
    )
    parser.add_argument(
        "folder",
        nargs="?",
        default=".",
        help="Folder of the project (default: current)",
    )
    parser.add_argument(
        "--force", action="store_true", help="Replace the file if it exists"
    )
    arguments = parser.parse_args(argv)
    path = workspace_path(arguments.folder)
    if path.exists() and not arguments.force:
        print(f"{path} exists, not replaced (--force to replace it)")  # noqa: T201 (output of the command / asked by is_print)
        return 1
    write_workspace(arguments.folder)
    print(  # noqa: T201 (output of the command)
        f"Written: {path}; open it with: code {path.name} (or File > Open Workspace from File)"
    )
    return 0


def workspace_content(folder: str | Path = ".") -> str:
    """Text of the workspace: the folder, relative to the file, and the folder of the user, absolute."""
    folders = [
        {"path": ".", "name": Path(folder).resolve().name},
        {"path": paths.USER_DIR, "name": USER_FOLDER_NAME},
    ]
    body = json.dumps({"folders": folders}, indent=4)
    comment = "// Written by `pyleecan workspace`: the folder of the user is the one of this computer (not committed)\n"
    return comment + body + "\n"


def workspace_path(folder: str | Path = ".") -> Path:
    """Path of the workspace file of a folder: ``<folder>/<folder name>.code-workspace``."""
    folder = Path(folder).resolve()
    return folder / f"{folder.name}.code-workspace"


def write_workspace(folder: str | Path = ".") -> Path:
    """Write the workspace of a folder (replaced if it exists), the folder of the user created if needed."""
    init_user_dir()  # VS Code shows an error for a folder of the workspace which does not exist
    path = workspace_path(folder)
    path.write_text(workspace_content(folder), encoding="utf-8")
    return path
