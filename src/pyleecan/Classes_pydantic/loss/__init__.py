"""Generated classes of the loss sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.loss import Loss``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .loss import Loss as Loss
    from .loss_fea import LossFEA as LossFEA
    from .loss_model import LossModel as LossModel
    from .loss_model_bertotti import LossModelBertotti as LossModelBertotti
    from .loss_model_joule import LossModelJoule as LossModelJoule
    from .loss_model_magnet import LossModelMagnet as LossModelMagnet
    from .loss_model_proximity import LossModelProximity as LossModelProximity
    from .loss_model_steinmetz import LossModelSteinmetz as LossModelSteinmetz
    from .loss_model_windage_pyrhonen import LossModelWindagePyrhonen as LossModelWindagePyrhonen
    from .loss_model_winding import LossModelWinding as LossModelWinding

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
