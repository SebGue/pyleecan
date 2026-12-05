"""Files of the user, in the folder of the user (``USER_DIR``).

``USER_DIR`` only holds the files of the user: ``machines``, ``materials``, the configuration
and the log. An import creates nothing: ``init_user_dir`` (GUI) does.

v1 used the same folder and erased its sub-folders ``Machine`` and ``Material`` when its
version changed. v2 has its own sub-folders and configuration file, copies the files of the
user from the v1 ones once, and never writes nor deletes a v1 file.
"""

from hashlib import sha256
from importlib.resources import files
from json import loads
from logging import getLogger
from os import makedirs, walk
from os.path import basename, dirname, isdir, join, normcase, realpath, relpath
from shutil import copyfile

from pyleecan._core.config import paths
from pyleecan._core.config.loggers import GUI_LOG_NAME

USER_FOLDERS = {"machines": "Machine", "materials": "Material"}
"""{folder of the user: folder of v1}"""


def is_in(path, folder):
    """True if a path is in a folder (or is the folder)."""
    path, folder = normcase(realpath(str(path))), normcase(realpath(str(folder)))
    return path == folder or path.startswith(join(folder, ""))


def is_library_file(path) -> bool:
    """True for a file of the library (in the package: not to be written).

    Parameters
    ----------
    path : str
        Path of a file or of a folder

    Returns
    -------
    is_library : bool
        True for a file of the library
    """
    return bool(path) and is_in(path, paths.DATA_DIR)


def init_user_dir() -> None:
    """Create the folders of the user, with their files of v1 (copied once)."""
    user_dir = paths.USER_DIR
    for name, v1_name in USER_FOLDERS.items():
        folder = join(user_dir, name)
        if isdir(folder):
            continue
        makedirs(folder)
        v1_folder = join(user_dir, v1_name)
        if isdir(v1_folder):
            copied = copy_user_files(v1_folder, folder)
            getLogger(GUI_LOG_NAME).info(
                "%d files of pyleecan v1 copied from %s to %s",
                copied,
                v1_folder,
                folder,
            )


def copy_user_files(v1_folder, folder) -> int:
    """Copy the files of a v1 folder, except the ones of the v1 library.

    Parameters
    ----------
    v1_folder : str
        Folder of v1: copies of the library and files of the user
    folder : str
        Folder to fill

    Returns
    -------
    count : int
        Number of files copied
    """
    library = _v1_library()
    count = 0
    for path, _, names in walk(v1_folder):
        for name in names:
            source = join(path, name)
            if _digest(source) in library.get(basename(name), ()):
                continue
            target = join(folder, relpath(source, v1_folder))
            makedirs(dirname(target), exist_ok=True)
            copyfile(source, target)
            count += 1
    return count


def _v1_library():
    """{file name: digests of its contents in the versions of v1}."""
    path = files("pyleecan._core.config").joinpath("v1_library.json")
    return loads(path.read_text(encoding="utf-8"))


def _digest(path):
    """Digest of a file, whatever its line endings."""
    with open(path, "rb") as file:
        return sha256(file.read().replace(b"\r\n", b"\n")).hexdigest()[:20]
