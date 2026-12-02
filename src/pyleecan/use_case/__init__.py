"""Use cases: studies defined once (simulation, values asked, references), run at a fidelity.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.use_case import UseCase``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.use_case.reference import Reference
    from pyleecan.use_case.use_case import UseCase
    from pyleecan.use_case.use_case_lut import UseCaseLUT
    from pyleecan.use_case.use_case_result import UseCaseResult

__all__ = [
    "Reference",
    "UseCase",
    "UseCaseLUT",
    "UseCaseResult",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Reference": "reference",
        "UseCase": "use_case",
        "UseCaseLUT": "use_case_lut",
        "UseCaseResult": "use_case_result",
    },
)
