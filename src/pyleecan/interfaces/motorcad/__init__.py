"""Generated classes of the converter sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.converter import Convert``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.converter.convert import Convert
    from pyleecan.converter.convert_mc import ConvertMC
    from pyleecan.converter.rule import Rule
    from pyleecan.converter.rule_complex import RuleComplex
    from pyleecan.converter.rule_equation import RuleEquation
    from pyleecan.converter.rule_simple import RuleSimple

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
