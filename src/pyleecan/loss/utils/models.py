"""Loss models of the groups of a mesh (``LossFEA``, ``Magnetics.get_loss_models``)."""

from __future__ import annotations

from collections.abc import Iterable

from pyleecan.loss.loss_model import LossModel
from pyleecan.loss.loss_model_bertotti import LossModelBertotti
from pyleecan.loss.loss_model_joule import LossModelJoule
from pyleecan.loss.loss_model_magnet import LossModelMagnet
from pyleecan.loss.loss_model_proximity import LossModelProximity
from pyleecan.loss.loss_model_steinmetz import LossModelSteinmetz
from pyleecan.loss.loss_model_windage_pyrhonen import LossModelWindagePyrhonen


def get_loss_models(
    groups: Iterable[str],
    *,
    type_loss_model_core: str = "Steinmetz",
    is_stacking_factor: bool = True,
    k_hy: float | None = None,
    k_ed: float | None = None,
    k_ex: float | None = None,
    alpha_B: float | None = None,
    alpha_f: float | None = None,
    k_p: float | None = None,
    type_skin_effect: int = 1,
    is_joule: bool = True,
    is_windage: bool = False,
) -> dict[str, LossModel]:
    """Loss models of the groups of a mesh, by name of the losses.

    The cores ("stator core", "rotor core": Bertotti or Steinmetz), the windings of the stator ("stator joule" if
    ``is_joule``, "stator proximity"), the magnets ("rotor magnets") and the air gap ("airgap windage" if
    ``is_windage``): a model for each group present.

    Parameters
    ----------
    groups : iterable of str
        Groups of the mesh ("stator core", "stator winding", "rotor core", "rotor magnets", "airgap")
    type_loss_model_core : {"Bertotti", "Steinmetz"}
        Loss model of the cores
    is_stacking_factor : bool
        True to account for the stacking factor of the laminations in the core losses
    k_hy : float or None
        Hysteresis loss coefficient of the cores (None: fitted on the loss curves of the material) [W/(m3*T2*Hz)]
    k_ed : float or None
        Eddy-current loss coefficient of the cores [W/(m3*T2*Hz2)]
    k_ex : float or None
        Excess loss coefficient of the cores (Bertotti) [W/(m3*T2*Hz2)]
    alpha_B : float or None
        Exponent of the flux density of the core losses
    alpha_f : float or None
        Exponent of the frequency of the core losses (Steinmetz)
    k_p : float or None
        Proximity loss coefficient [W/(m3*T2*Hz2)]
    type_skin_effect : int
        Skin effect of the resistance of the Joule losses (0 to ignore it, 1 to consider it)
    is_joule : bool
        True for the Joule losses of the stator winding
    is_windage : bool
        True for the windage losses of the air gap

    Returns
    -------
    loss_models : dict
        Loss models by name of the losses
    """
    if type_loss_model_core not in ("Bertotti", "Steinmetz"):
        raise ValueError(
            f"Loss model of the cores: 'Bertotti' or 'Steinmetz', not {type_loss_model_core!r}"
        )
    groups = list(groups)

    def core(group: str) -> LossModel:
        """Loss model of a core."""
        if type_loss_model_core == "Bertotti":
            return LossModelBertotti(
                group=group,
                k_hy=k_hy,
                k_ed=k_ed,
                k_ex=k_ex,
                alpha_B=alpha_B,
                is_stacking_factor=is_stacking_factor,
            )
        return LossModelSteinmetz(
            group=group,
            k_hy=k_hy,
            k_ed=k_ed,
            alpha_f=alpha_f,
            alpha_B=alpha_B,
            is_stacking_factor=is_stacking_factor,
        )

    # In the order of LossFEA (the name of its overall losses)
    models: dict[str, LossModel] = {}
    if "stator core" in groups:
        models["stator core"] = core("stator core")
    if "stator winding" in groups:
        if is_joule:
            models["stator joule"] = LossModelJoule(
                group="stator winding", type_skin_effect=type_skin_effect
            )
        models["stator proximity"] = LossModelProximity(group="stator winding", k_p=k_p)
    if "rotor core" in groups:
        models["rotor core"] = core("rotor core")
    if "rotor magnets" in groups:
        models["rotor magnets"] = LossModelMagnet(group="rotor magnets")
    if is_windage and "airgap" in groups:
        models["airgap windage"] = LossModelWindagePyrhonen(group="airgap")
    return models
