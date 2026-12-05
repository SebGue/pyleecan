"""Electrical: the loss models of the electrical model."""

from pyleecan import load_machine
from pyleecan.electrical import Electrical
from pyleecan.loss import LossModelJoule
from pyleecan.machine import LamSlot


def test_get_loss_models():
    """The Joule losses of the stator winding; none without winding."""
    machine = load_machine("Toyota_Prius")
    loss_dict = Electrical().get_loss_models(machine=machine, type_skin_effect=0)
    assert list(loss_dict) == ["stator joule"]
    assert isinstance(loss_dict["stator joule"], LossModelJoule)
    assert loss_dict["stator joule"].type_skin_effect == 0
    machine.stator = LamSlot(is_stator=True)  # A lamination without winding
    assert Electrical().get_loss_models(machine=machine) == {}
