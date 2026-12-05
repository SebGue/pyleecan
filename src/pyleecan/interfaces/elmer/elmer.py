"""Abstract parent class for all Elmer related convienence classes."""

from __future__ import annotations

from typing import ClassVar

from pyleecan._core.pyleecan_model import PyleecanModel


class Elmer(PyleecanModel):
    """Abstract parent class for all Elmer related convienence classes

    Attributes
    ----------
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Elmer"
    """

    WHITESPACE: ClassVar[str] = " "
    """Separator of the keywords and values in a file of Elmer"""
    INDENT: ClassVar[str] = 2 * WHITESPACE
    """Indentation of the lines of a section"""
    COMMENT: ClassVar[str] = "! "
    """Beginning of a comment in a file of Elmer"""
    NEWLINE: ClassVar[str] = "\n"
    """End of a line"""
    END: ClassVar[str] = "End"
    """Keyword closing a section"""

    logger_name: str = "Pyleecan.Elmer"
    """Name of the logger to use"""
