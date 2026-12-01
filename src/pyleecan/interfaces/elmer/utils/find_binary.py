"""Programs of Elmer."""

from shutil import which


def find_binary(name: str) -> str:
    """Path of a program of Elmer ("ElmerGrid", "ElmerSolver"), found in the PATH.

    Raises
    ------
    FileNotFoundError
        The program is not found
    """
    path = which(name)
    if path is None:
        raise FileNotFoundError(
            f"{name} is not found: install Elmer and add its folder to the PATH"
        )
    return path
