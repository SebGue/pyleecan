"""Saving of the Pyleecan objects."""

import os
from datetime import datetime
from logging import getLogger
from shutil import move
from tempfile import mkstemp

import orjson

from pyleecan import __version__
from pyleecan._core.base import PyleecanBase
from pyleecan._core.errors import FormatError
from pyleecan._core.io.encoding import FORMAT, encode
from pyleecan._core.logger_context import get_logger
from pyleecan.definitions import PACKAGE_NAME

SPLIT_CLASSES = ("Simulation", "Machine", "Material", "HoleUD", "SlotUD", "SlotUD2")
"""Classes (and daughter classes) saved in their own file in folder mode"""


class Saver:
    """Save an object in a ``.json`` file, or in several ones (folder mode).

    Parameters
    ----------
    obj : object
        Pyleecan object, list or dict of objects
    """

    def __init__(self, obj):
        self.obj = obj
        is_object = isinstance(obj, PyleecanBase)
        self.logger = get_logger(obj) if is_object else getLogger("Pyleecan")

    def save(self, path="", is_folder=False, type_handle_old=2):
        """Save the object.

        Parameters
        ----------
        path : str
            Path of the file, or of the folder in folder mode (default: the path of the
            object, else its name in the current folder)
        is_folder : bool
            True to save the simulation, the machine and the materials in their own files
        type_handle_old : int
            Old files in folder mode: 0 nothing, 1 deleted, 2 moved to "Backup"
        """
        path = self._path(path, is_folder)
        data = encode(self.obj)
        folder, name = os.path.split(path)
        if is_folder:
            folder = path.removesuffix(".json")
            name = os.path.basename(folder) + ".json"
            os.makedirs(folder, exist_ok=True)
            self._clean(folder, type_handle_old)
        elif folder:
            os.makedirs(folder, exist_ok=True)
        data = self._with_header(data)
        contents = {name: data}
        if is_folder:
            contents[name] = {
                key: self._split(value, _split_classes(), folder, contents)
                for key, value in data.items()
            }
        kind = type(self.obj).__name__
        where = (
            f"folder '{folder}' ({len(contents)} files)" if is_folder else f"'{path}'"
        )
        self.logger.info("Saving %s to %s.", kind, where)
        for file_name, content in contents.items():
            _write(os.path.join(folder, file_name), content)

    def _clean(self, folder, type_handle_old):
        """Delete or move the old files of a folder."""
        if type_handle_old == 0:
            return
        for name in os.listdir(folder):
            if not name.endswith(".json"):
                continue
            path = os.path.join(folder, name)
            try:
                if type_handle_old == 1:
                    os.remove(path)
                else:
                    backup = os.path.join(folder, "Backup")
                    os.makedirs(backup, exist_ok=True)
                    move(path, backup)
            except OSError as error:
                self.logger.error("Old file %s kept while saving: %s", path, error)

    @staticmethod
    def _file_name(base, folder, contents):
        """Name of a file which does not exist."""
        name, number = f"{base}.json", 0
        while name in contents or os.path.isfile(os.path.join(folder, name)):
            number += 1
            name = f"{base}_{number:05d}.json"
        return name

    def _path(self, path, is_folder):
        path = str(path).replace("\\", "/")  # "\\t" in a path
        if not path:
            path = getattr(self.obj, "path", None) or ""
        if not path:
            name = getattr(self.obj, "name", None) or type(self.obj).__name__
            stamp = datetime.now().strftime("%Y_%m_%d-%Hh%Mmin%Ss-")
            path = stamp + name if is_folder else name + ".json"
        extension = os.path.splitext(path)[1].lower()
        if extension in (".h5", ".hdf5", ".pkl") or path.endswith(".json.gz"):
            raise FormatError(f"{path}: objects are saved in .json files")
        if not is_folder and extension != ".json":
            path += ".json"
        return path

    def _split(self, data, classes, folder, contents):
        """Data with the name of the file in place of the objects saved apart."""
        if isinstance(data, list):
            return [self._split(item, classes, folder, contents) for item in data]
        if not isinstance(data, dict):
            return data
        data = {
            key: self._split(value, classes, folder, contents)
            for key, value in data.items()
        }
        if data.get("__class__") not in classes:
            return data
        if "name" in data and not data["name"]:
            return data
        name = self._file_name(data.get("name") or data["__class__"], folder, contents)
        contents[name] = data
        return name

    @staticmethod
    def _with_header(data):
        if not isinstance(data, dict) or "__class__" not in data:
            return data  # List or dict of objects
        return {
            "__class__": data["__class__"],
            "__format__": FORMAT,
            "__version__": f"{PACKAGE_NAME}_{__version__}",
            "__save_date__": datetime.now().strftime("%Y_%m_%d %Hh%Mmin%Ss"),
            **data,
        }


def _split_classes():
    from pyleecan._core.class_info import ClassInfo

    classes = ClassInfo().get_dict()
    names = set(SPLIT_CLASSES)
    for name in SPLIT_CLASSES:
        names.update(classes[name]["daughters"])
    return names


def _write(path, data):
    """Write a file (an interrupted save keeps the previous one)."""
    content = orjson.dumps(data, option=orjson.OPT_INDENT_2)
    descriptor, temporary = mkstemp(suffix=".tmp", dir=os.path.dirname(path) or ".")
    try:
        with os.fdopen(descriptor, "wb") as file:
            file.write(content)
        os.replace(temporary, path)
    except BaseException:
        if os.path.isfile(temporary):
            os.remove(temporary)
        raise


def save(obj, save_path="", is_folder=False, type_handle_old=2):
    """Save an object (see ``Saver.save``)."""
    Saver(obj).save(save_path, is_folder=is_folder, type_handle_old=type_handle_old)
