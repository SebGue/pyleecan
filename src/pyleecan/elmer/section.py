# v2
# Experimental pydantic model generated from Generator/ClassesRef/Elmer/Section.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

from io import StringIO
from typing import Any, ClassVar

from pydantic import Field

from pyleecan.classes_common.errors import ElmerSectionError
from pyleecan.Classes_pydantic.elmer.elmer import Elmer


class Section(Elmer):
    """Class to setup a section of an Elmer Solver Input File

    Attributes
    ----------
    section : str
        Name of the section
        Default: ""
    id : int or None
        Index of a numbered section
        Default: None
    comment : str
        Section global comment
        Default: ""
    _statements : dict or None
        internal dict to store the sections statements
        Default: {}
    _comments : dict or None
        internal dict to store comments on single statements
        Default: {}
    """

    section: str = ""
    """Name of the section"""
    id: int | None = None
    """Index of a numbered section"""
    comment: str = ""
    """Section global comment"""

    statements: dict[str, Any] = Field(alias="_statements", default_factory=dict)
    """internal dict to store the sections statements"""
    comments: dict[str, Any] = Field(alias="_comments", default_factory=dict)
    """internal dict to store comments on single statements"""
    _package: ClassVar[str] = "Elmer"
    """Name of the package of the legacy class module"""

    @property
    def _statements(self):
        """Legacy name of statements"""
        return self.statements

    @_statements.setter
    def _statements(self, value):
        self.statements = value

    @property
    def _comments(self):
        """Legacy name of comments"""
        return self.comments

    @_comments.setter
    def _comments(self, value):
        self.comments = value

    # Inlined from Methods.Elmer.Section.__delitem__
    def __delitem__(self, key) -> None:
        """Called to implement deletion of self[key]."""
        self._statements.__delitem__(key)
        self._comments.__delitem__(key)

    # Inlined from Methods.Elmer.Section.__getitem__
    def __getitem__(self, idx):
        """Method to behave like a dict and get the value (and comment as a tuple)"""
        value = self._statements.__getitem__(idx)
        comment = self._comments.__getitem__(idx)
        return (value, comment)

    # Inlined from Methods.Elmer.Section.__iter__
    def __iter__(self):
        """Method to behave like a dict and iterate the keys"""
        return self._statements.__iter__()

    # Inlined from Methods.Elmer.Section.__len__
    def __len__(self) -> int:
        """Method to behave like a dict and the number of keys"""
        return self._statements.__len__()

    # Inlined from Methods.Elmer.Section.__missing__
    def __missing__(self, key):
        """method to implement self[key] for dict subclasses when key is not in the dict."""
        return self._statements.__missing__(key)

    # Inlined from Methods.Elmer.Section.__reversed__
    def __reversed__(self):
        """Built-in to implement reverse iteration"""
        return self._statements.__reversed__()

    # Inlined from Methods.Elmer.Section.__setitem__
    def __setitem__(self, key, value) -> None:
        """Called to implement assignment to self[key]."""
        if isinstance(value, tuple):
            self._statements.__setitem__(key, value[0])
            if len(tuple) >= 1:
                self._comments.__setitem__(key, value[1])
            else:
                self._comments.__setitem__(key, None)
        else:
            self._statements.__setitem__(key, value)
            self._comments.__setitem__(key, None)

    # Inlined from Methods.Elmer.Section.keys
    def keys(self):
        """Return keys to behave like a dict"""
        return self._statements.keys()

    # Inlined from Methods.Elmer.Section.pop
    def pop(self, key):
        """
        Remove the item with the given key and return it.
        """
        if key not in self.keys():
            raise ElmerSectionError("Key doesn't exist.")

        value = self._statements.pop(key)
        comment = self._comments.pop(key)

        return (value, comment)

    # Inlined from Methods.Elmer.Section.write
    def write(self, stream=None):
        """Write the Elmer SIF section to a stream. If no stream is given, the method
        will return a StringIO.
        """
        if not stream:
            stream = StringIO()

        # if section has an 'id' write a numbered sections
        if self.id:
            nbr = str(self.id)
        else:
            nbr = ""

        # write section header
        stream.write(self.NEWLINE)
        if self.comment:
            stream.write("! " + self.comment)
            stream.write(self.NEWLINE)
        stream.write(self.section + " " + nbr)

        # write section entries
        for key in self.keys():
            n = ""
            value, comment = self[key]
            if isinstance(value, list) and len(value) > 1:
                n = "(" + str(len(value)) + ")"
            stream.write(self.NEWLINE + self.INDENT)
            stream.write(key + n + " = " + self._convert(value))
            if comment:
                stream.write(self.INDENT + "! " + comment)

        # end section
        stream.write(self.NEWLINE + self.END + self.NEWLINE)

        return stream

    @staticmethod
    def _convert(value, get_type: bool = True):
        """internal method to convert the data corresponding to Elmer SIF needs"""
        if isinstance(value, File):  # check before str due to inheretance
            return "File " * get_type + f'"{value}"'

        if isinstance(value, str):
            return "String " * get_type + f'"{value}"'

        if isinstance(value, float):
            return "Real " * get_type + f"{value}"

        if isinstance(value, bool):
            return "Logical " * get_type + f"{value}"

        if isinstance(value, int):
            return "Integer " * get_type + f"{value}"

        if isinstance(value, list):
            val_str = ""
            for idx, val in enumerate(value):
                get_type = True if idx == 0 else False
                val_str += Section._convert(val, get_type=get_type) + " "
            return val_str

        if isinstance(value, Variable):
            return (
                "Variable "
                + value.name
                + Section.NEWLINE
                + 2 * Section.INDENT
                + Section._convert(value.value)
            )

        if isinstance(value, MATC):
            return f'Real MATC "{value.expr}"'


class File(str):
    pass


class Variable:
    def __init__(self, name=None, value=None) -> None:
        self.name = name
        self.value = value


class MATC:
    def __init__(self, expr=None) -> None:
        self.expr = expr
