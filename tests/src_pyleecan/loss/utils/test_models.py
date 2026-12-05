"""Loss models by physical model: electrical, magnetic and mechanical."""

import pytest

from pyleecan.loss import (
    LossModelBertotti,
    LossModelJoule,
    LossModelMagnet,
    LossModelProximity,
    LossModelSteinmetz,
    LossModelWindagePyrhonen,
)
from pyleecan.loss.utils.models import (
    get_loss_models_elec,
    get_loss_models_mag,
    get_loss_models_mech,
)

GROUPS = ["stator core", "stator winding", "rotor core", "rotor magnets", "airgap"]
"""Groups of the mesh of a PMSM"""


def test_elec():
    models = get_loss_models_elec(GROUPS, type_skin_effect=0)
    assert list(models) == ["stator joule"]
    assert isinstance(models["stator joule"], LossModelJoule)
    assert models["stator joule"].type_skin_effect == 0
    assert get_loss_models_elec(["stator core"]) == {}


def test_mag():
    models = get_loss_models_mag(GROUPS, k_p=2.0)
    assert list(models) == [
        "stator core",
        "stator proximity",
        "rotor core",
        "rotor magnets",
    ]
    assert isinstance(models["rotor core"], LossModelSteinmetz)
    assert isinstance(models["stator proximity"], LossModelProximity)
    assert models["stator proximity"].k_p == 2.0
    assert isinstance(models["rotor magnets"], LossModelMagnet)
    models = get_loss_models_mag(["rotor core"], type_loss_model_core="Bertotti")
    assert isinstance(models["rotor core"], LossModelBertotti)
    with pytest.raises(ValueError, match="Bertotti"):
        get_loss_models_mag(GROUPS, type_loss_model_core="Other")


def test_mech():
    models = get_loss_models_mech(GROUPS)
    assert list(models) == ["windage"]
    assert isinstance(models["windage"], LossModelWindagePyrhonen)
    assert get_loss_models_mech(["stator core"]) == {}
