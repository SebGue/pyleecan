"""Generated classes of the loss sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.loss import Loss``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.loss.loss import Loss
    from pyleecan.loss.loss_fea import LossFEA
    from pyleecan.loss.loss_model import LossModel
    from pyleecan.loss.loss_model_bertotti import LossModelBertotti
    from pyleecan.loss.loss_model_joule import LossModelJoule
    from pyleecan.loss.loss_model_magnet import LossModelMagnet
    from pyleecan.loss.loss_model_proximity import LossModelProximity
    from pyleecan.loss.loss_model_steinmetz import LossModelSteinmetz
    from pyleecan.loss.loss_model_windage_pyrhonen import LossModelWindagePyrhonen
    from pyleecan.loss.loss_model_winding import LossModelWinding

__all__ = [
    "Loss",
    "LossFEA",
    "LossModel",
    "LossModelBertotti",
    "LossModelJoule",
    "LossModelMagnet",
    "LossModelProximity",
    "LossModelSteinmetz",
    "LossModelWindagePyrhonen",
    "LossModelWinding",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Loss": "loss",
        "LossFEA": "loss_fea",
        "LossModel": "loss_model",
        "LossModelBertotti": "loss_model_bertotti",
        "LossModelJoule": "loss_model_joule",
        "LossModelMagnet": "loss_model_magnet",
        "LossModelProximity": "loss_model_proximity",
        "LossModelSteinmetz": "loss_model_steinmetz",
        "LossModelWindagePyrhonen": "loss_model_windage_pyrhonen",
        "LossModelWinding": "loss_model_winding",
    },
)
