"""Classes of the Motor-CAD interface (conversion of the machines).

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.interfaces.motorcad import Convert``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.interfaces.motorcad.convert import Convert
    from pyleecan.interfaces.motorcad.convert_mc import ConvertMC
    from pyleecan.interfaces.motorcad.rule import Rule
    from pyleecan.interfaces.motorcad.rule_complex import RuleComplex
    from pyleecan.interfaces.motorcad.rule_equation import RuleEquation
    from pyleecan.interfaces.motorcad.rule_simple import RuleSimple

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
