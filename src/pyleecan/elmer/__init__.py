"""Generated classes of the elmer sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.elmer import Elmer``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.elmer.elmer import Elmer as Elmer
    from pyleecan.Classes_pydantic.elmer.elmer_results import ElmerResults as ElmerResults
    from pyleecan.Classes_pydantic.elmer.elmer_results_vtu import ElmerResultsVTU as ElmerResultsVTU
    from pyleecan.Classes_pydantic.elmer.section import Section as Section
    from pyleecan.Classes_pydantic.elmer.solver_input_file import SolverInputFile as SolverInputFile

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
