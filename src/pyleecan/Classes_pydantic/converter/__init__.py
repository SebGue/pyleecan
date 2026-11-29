"""Generated classes of the converter sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.converter import Convert``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .convert import Convert as Convert
    from .convert_mc import ConvertMC as ConvertMC
    from .rule import Rule as Rule
    from .rule_complex import RuleComplex as RuleComplex
    from .rule_equation import RuleEquation as RuleEquation
    from .rule_simple import RuleSimple as RuleSimple

__all__ = [
    "Convert",
    "ConvertMC",
    "Rule",
    "RuleComplex",
    "RuleEquation",
    "RuleSimple",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Convert": "convert",
        "ConvertMC": "convert_mc",
        "Rule": "rule",
        "RuleComplex": "rule_complex",
        "RuleEquation": "rule_equation",
        "RuleSimple": "rule_simple",
    },
)
