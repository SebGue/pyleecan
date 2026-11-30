"""Generated classes of the elmer sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.elmer import Elmer``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.elmer.elmer import Elmer
    from pyleecan.elmer.elmer_results import ElmerResults
    from pyleecan.elmer.elmer_results_vtu import ElmerResultsVTU
    from pyleecan.elmer.section import Section
    from pyleecan.elmer.solver_input_file import SolverInputFile

__all__ = [
    "Elmer",
    "ElmerResults",
    "ElmerResultsVTU",
    "Section",
    "SolverInputFile",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Elmer": "elmer",
        "ElmerResults": "elmer_results",
        "ElmerResultsVTU": "elmer_results_vtu",
        "Section": "section",
        "SolverInputFile": "solver_input_file",
    },
)
