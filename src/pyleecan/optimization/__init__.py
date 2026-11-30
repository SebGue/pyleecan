"""Generated classes of the optimization sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.optimization import OptiBayesAlg``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.optimization.opti_bayes_alg import OptiBayesAlg
    from pyleecan.optimization.opti_bayes_alg_smoot import OptiBayesAlgSmoot
    from pyleecan.optimization.opti_constraint import OptiConstraint
    from pyleecan.optimization.opti_design_var import OptiDesignVar
    from pyleecan.optimization.opti_design_var_interval import OptiDesignVarInterval
    from pyleecan.optimization.opti_design_var_set import OptiDesignVarSet
    from pyleecan.optimization.opti_gen_alg import OptiGenAlg
    from pyleecan.optimization.opti_gen_alg_nsga2_deap import OptiGenAlgNsga2Deap
    from pyleecan.optimization.opti_objective import OptiObjective
    from pyleecan.optimization.opti_problem import OptiProblem
    from pyleecan.optimization.opti_solver import OptiSolver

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
