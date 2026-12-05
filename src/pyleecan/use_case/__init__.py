"""Use cases: studies defined once (simulation, variants compared, values asked, references), run at a fidelity.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.use_case import UseCase``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.use_case.reference import Reference
    from pyleecan.use_case.use_case import UseCase
    from pyleecan.use_case.use_case_lut_dq import UseCaseLUTdq
    from pyleecan.use_case.use_case_mtpa import UseCaseMTPA
    from pyleecan.use_case.use_case_result import UseCaseResult
    from pyleecan.use_case.use_case_simu import UseCaseSimu

__all__ = [
    "Reference",
    "UseCase",
    "UseCaseLUTdq",
    "UseCaseMTPA",
    "UseCaseResult",
    "UseCaseSimu",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Reference": "reference",
        "UseCase": "use_case",
        "UseCaseLUTdq": "use_case_lut_dq",
        "UseCaseMTPA": "use_case_mtpa",
        "UseCaseResult": "use_case_result",
        "UseCaseSimu": "use_case_simu",
    },
)
