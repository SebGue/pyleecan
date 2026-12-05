from __future__ import annotations

from typing import TYPE_CHECKING, cast

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.loss.utils.models import get_loss_models_mech
from pyleecan.mechanics.stress import Stress

if TYPE_CHECKING:
    from pyleecan.loss.loss_model import LossModel
    from pyleecan.output.out_loss import LossName
    from pyleecan.output.output import Output


class Mechanics(PyleecanModel):
    """Mechanical model: its sub-models (stress, later the modal analysis, vibrations and noise) and its losses.

    Attributes
    ----------
    logger_name : str, default "Pyleecan.Mechanics"
        Name of the logger to use
    stress : Stress or None, default None
        Stress model (StressElmer...): deformations and stresses of the machine; None: not computed
    """

    logger_name: str = "Pyleecan.Mechanics"
    stress: Stress | None = None

    def get_loss_models(self) -> dict[LossName, LossModel]:
        """Loss models of the losses of the mechanical model: the windage losses of the air gap.

        As the ones of ``LossFEA`` (``pyleecan.loss.utils.models.get_loss_models_mech``); the bearing losses later.

        Returns
        -------
        loss_dict : dict
            Loss models by name of the losses ("windage")
        """
        return cast("dict[LossName, LossModel]", get_loss_models_mech(["airgap"]))

    def run(self, *, output: Output) -> None:
        """Run the sub-models of the mechanical model.

        Parameters
        ----------
        output : Output
            Output of the simulation
        """
        if self.stress is not None:
            self.stress.run(output=output)
