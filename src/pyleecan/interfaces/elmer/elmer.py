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
    INDENT: ClassVar[str] = 2 * WHITESPACE
    COMMENT: ClassVar[str] = "! "
    NEWLINE: ClassVar[str] = "\n"
    END: ClassVar[str] = "End"

    logger_name: str = "Pyleecan.Elmer"
    """Name of the logger to use"""
