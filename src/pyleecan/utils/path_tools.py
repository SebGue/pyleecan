import re
from os.path import abspath, isfile, join, normpath

from pyleecan._core.errors import FileError
from pyleecan._core.errors import PathImportError as ImportError


def importName(modulename, name, ignore_error: bool = False):
    """Import a named object from a module in the context of this function."""
    try:
        module = __import__(modulename, globals(), locals(), [name])
        return vars(module)[name]
    except Exception:
        if ignore_error:
            return None
        else:
            raise ImportError(
                f"ERROR: wildcard <{name}> could not be imported "
                + f"from module {modulename}"
            )


def rel_file_path(file_path, wildcard):
    """try to generate relative file path with given wildcard"""
    root_path = importName("..definitions", wildcard, ignore_error=True)
    if root_path:
        root_path = normpath(abspath(root_path))
        file_ = normpath(abspath(file_path))
        idx = len(root_path)
        # print(f"rel_file_path: {root_path}, <{wildcard}>")
        # print(f"file:          {file_[:idx]}")
        if file_[:idx].lower() == root_path.lower():
            file_path = f"<{wildcard}>" + file_[idx:]

    return file_path


def abs_file_path(file_path, is_check: bool = True):
    """check a file path for a wildcard and replace it to get the abs path"""
    file_path = file_path.replace("\\", "/")
    if "<" in file_path and ">" in file_path:
        match = re.search(r"\<([A-Za-z0-9_]+)\>", file_path)
        if match is None:
            raise FileError("ERROR: wrong wildcard in the path " + file_path)
        wildcard = match.group(1)
        root_path = importName("pyleecan.definitions", wildcard)
        file_path = file_path.replace("<" + wildcard + ">/", "")
        file_path = join(root_path, file_path).replace("\\", "/")

    if not isfile(file_path) and is_check:
        raise FileError("ERROR: The file doesn't exist " + file_path)

    return file_path
