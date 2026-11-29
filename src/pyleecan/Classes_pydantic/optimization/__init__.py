"""Generated classes of the optimization sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.optimization import OptiBayesAlg``.
"""

from typing import TYPE_CHECKING

from pyleecan.classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.Classes_pydantic.optimization.opti_bayes_alg import OptiBayesAlg as OptiBayesAlg
    from pyleecan.Classes_pydantic.optimization.opti_bayes_alg_smoot import OptiBayesAlgSmoot as OptiBayesAlgSmoot
    from pyleecan.Classes_pydantic.optimization.opti_constraint import OptiConstraint as OptiConstraint
    from pyleecan.Classes_pydantic.optimization.opti_design_var import OptiDesignVar as OptiDesignVar
    from pyleecan.Classes_pydantic.optimization.opti_design_var_interval import OptiDesignVarInterval as OptiDesignVarInterval
    from pyleecan.Classes_pydantic.optimization.opti_design_var_set import OptiDesignVarSet as OptiDesignVarSet
    from pyleecan.Classes_pydantic.optimization.opti_gen_alg import OptiGenAlg as OptiGenAlg
    from pyleecan.Classes_pydantic.optimization.opti_gen_alg_nsga2_deap import OptiGenAlgNsga2Deap as OptiGenAlgNsga2Deap
    from pyleecan.Classes_pydantic.optimization.opti_objective import OptiObjective as OptiObjective
    from pyleecan.Classes_pydantic.optimization.opti_problem import OptiProblem as OptiProblem
    from pyleecan.Classes_pydantic.optimization.opti_solver import OptiSolver as OptiSolver

__all__ = [
    "OptiBayesAlg",
    "OptiBayesAlgSmoot",
    "OptiConstraint",
    "OptiDesignVar",
    "OptiDesignVarInterval",
    "OptiDesignVarSet",
    "OptiGenAlg",
    "OptiGenAlgNsga2Deap",
    "OptiObjective",
    "OptiProblem",
    "OptiSolver",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "OptiBayesAlg": "opti_bayes_alg",
        "OptiBayesAlgSmoot": "opti_bayes_alg_smoot",
        "OptiConstraint": "opti_constraint",
        "OptiDesignVar": "opti_design_var",
        "OptiDesignVarInterval": "opti_design_var_interval",
        "OptiDesignVarSet": "opti_design_var_set",
        "OptiGenAlg": "opti_gen_alg",
        "OptiGenAlgNsga2Deap": "opti_gen_alg_nsga2_deap",
        "OptiObjective": "opti_objective",
        "OptiProblem": "opti_problem",
        "OptiSolver": "opti_solver",
    },
)
