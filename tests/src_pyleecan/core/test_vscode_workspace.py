"""VS Code workspace: the folder and the folder of the user of pyleecan."""

import json
import subprocess
import sys

import pytest

from pyleecan._core.config import paths
from pyleecan._core.config.vscode_workspace import (
    USER_FOLDER_NAME,
    main,
    workspace_path,
)


@pytest.fixture
def user_dir(tmp_path, monkeypatch):
    folder = tmp_path / "user" / "pyleecan"
    monkeypatch.setattr(paths, "USER_DIR", folder.as_posix())
    return folder


def read_workspace(path):
    """Workspace without its comment line (JSON with comments, read by VS Code)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines[0].startswith("//")
    return json.loads("\n".join(lines[1:]))


def test_workspace_folders(tmp_path, user_dir):
    project = tmp_path / "my_study"
    project.mkdir()
    assert main([str(project)]) == 0
    path = project / "my_study.code-workspace"
    assert workspace_path(project) == path
    assert read_workspace(path)["folders"] == [
        {"path": ".", "name": "my_study"},
        {"path": user_dir.as_posix(), "name": USER_FOLDER_NAME},
    ]
    assert user_dir.is_dir()  # Created: VS Code shows an error for a missing folder


def test_workspace_not_replaced(tmp_path, user_dir):
    path = workspace_path(tmp_path)
    path.write_text("{}", encoding="utf-8")
    assert main([str(tmp_path)]) == 1
    assert path.read_text(encoding="utf-8") == "{}"
    assert main([str(tmp_path), "--force"]) == 0
    assert read_workspace(path)["folders"][1]["path"] == user_dir.as_posix()


def test_workspace_command(tmp_path):
    """``python -m pyleecan workspace``: the folder of the user of the environment (PYLEECAN_USER_DIR)."""
    result = subprocess.run(
        [sys.executable, "-m", "pyleecan", "workspace", str(tmp_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "Written" in result.stdout
    assert (
        read_workspace(workspace_path(tmp_path))["folders"][1]["path"] == paths.USER_DIR
    )
