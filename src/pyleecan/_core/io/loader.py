"""Loading of the Pyleecan objects."""

import gzip
import json
import os

import orjson
from pydantic import ValidationError

from pyleecan._core.class_lookup import import_class
from pyleecan._core.errors import (
    FormatError,
    LoadMissingFileError,
    LoadWrongDictClassError,
    LoadWrongTypeError,
)
from pyleecan._core.io.encoding import decode
from pyleecan._core.io.retrocompatibility import convert_init_dict
from pyleecan._core.loading import loading
from pyleecan._core.validation_errors import check_error

V1_FORMATS = {
    ".h5": "convert it with the migration tool (pyleecan-migrate files)",
    ".hdf5": "convert it with the migration tool (pyleecan-migrate files)",
    ".pkl": "save the object again as .json or .h5 with pyleecan v1",
}
"""Formats of v1 which are not read"""


class Loader:
    """Load the objects of the files: ``.json`` (folder mode too), v1 ``.json.gz``."""

    @staticmethod
    def build(data, folder=None):
        """Objects of the content of a file (lists and dicts of objects too).

        Parameters
        ----------
        data : object
            Content of a file
        folder : str
            Folder of the file, for the files that it names

        Returns
        -------
        obj : object
            Object, list or dict of objects
        """
        if isinstance(data, list):
            return [Loader.build(item, folder) for item in data]
        if not isinstance(data, dict):
            return data
        if "__class__" not in data:
            return {key: Loader.build(item, folder) for key, item in data.items()}
        cls = import_class(data["__class__"])
        try:
            with loading(folder):
                return cls.model_validate(data)
        except ValidationError as error:
            raise check_error(cls, error) from error

    @staticmethod
    def find_file(path):
        """File of a path: the path, its extension added, or the file of a folder.

        Raises
        ------
        LoadMissingFileError
            If there is no file
        """
        path = str(path).rstrip("\\/")
        if os.path.isdir(path):  # Folder mode: the file has the name of the folder
            path = path + "/" + os.path.basename(path.replace("\\", "/"))
        if not os.path.splitext(path)[1]:
            for extension in (".json.gz", ".json"):
                if os.path.isfile(path + extension):
                    path += extension
                    break
        if not os.path.isfile(path):
            raise LoadMissingFileError(path + " doesn't exist")
        return path

    @staticmethod
    def load(source):
        """Object of a file, or of its content.

        Parameters
        ----------
        source : str or dict
            Path of a file (of a folder in folder mode), or data of an object

        Returns
        -------
        obj : object
            Pyleecan object
        """
        folder = None
        if isinstance(source, dict):
            data = decode(source)
        else:
            path, data = Loader.read(source)
            folder = os.path.dirname(path)
        if not isinstance(data, dict):
            raise LoadWrongTypeError(
                f'Loaded file is of type "{type(data).__name__}", type "dict" expected.'
            )
        if "__class__" not in data:
            raise LoadWrongDictClassError('Key "__class__" missing in loaded file')
        convert_init_dict(data)  # Files of the older versions
        return Loader.build(data, folder)

    @staticmethod
    def load_collection(path, kind):
        """Objects of a file holding a list or a dict (kind)."""
        path, data = Loader.read(path)
        if type(data) is not kind:
            raise LoadWrongTypeError(
                f'Object is of type "{type(data).__name__}", type "{kind.__name__}" '
                "expected."
            )
        _convert_collections(data)
        return Loader.build(data, os.path.dirname(path))

    @staticmethod
    def parse(content):
        """Data of a JSON text (v1 wrote the not finite numbers NaN, Infinity)."""
        try:
            return orjson.loads(content)
        except orjson.JSONDecodeError:
            return json.loads(content)

    @staticmethod
    def read(path):
        """Content of a file.

        Parameters
        ----------
        path : str
            Path of the file, or of the folder in folder mode

        Returns
        -------
        path, data : str, object
            Path of the file, its content (the objects are dicts)
        """
        extension = os.path.splitext(str(path))[1].lower()
        if extension in V1_FORMATS and not os.path.isdir(path):
            raise FormatError(
                f"{path}: {extension} files are not read by pyleecan v2, "
                + V1_FORMATS[extension]
            )
        path = Loader.find_file(path)
        if not path.endswith((".json", ".json.gz")):
            raise FormatError("Load error: only json format supported: " + path)
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rb") as file:
            content = file.read().removeprefix(b"\xef\xbb\xbf")
        try:
            return path, decode(Loader.parse(content))
        except ValueError as error:
            raise ValueError(f"Error while loading {path}\n{error}") from error


def _convert_collections(data):
    if isinstance(data, dict):
        convert_init_dict(data)
    elif isinstance(data, list):
        for item in data:
            _convert_collections(item)
