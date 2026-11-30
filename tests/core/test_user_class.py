"""Class defined by a user (migration guide, "Your own classes")."""

from os.path import join
from typing import ClassVar

import pytest
from pydantic import Field

from pyleecan.slot import Slot, SlotW11
from pyleecan._core.class_lookup import import_class
from pyleecan._core.errors import CheckMinError
from pyleecan.definitions import DATA_DIR
from pyleecan._core.io.load import load


class SlotMine(Slot):
    """My slot"""

    W0: float = Field(default=0.01, ge=0)
    """Slot opening [m]"""

    _package: ClassVar[str] = "Slot"

    def comp_surface(self, lam=None, Ndisc=200):
        return self.W0**2


def test_user_class():
    slot = SlotMine(W0=0.02)
    assert slot.comp_surface() == 0.02**2
    assert SlotMine.model_fields["W0"].description == "Slot opening [m]"
    with pytest.raises(CheckMinError):
        slot.W0 = -1.0


def test_save_load(tmp_path):
    machine = load(join(DATA_DIR, "machine", "Toyota_Prius.json"))
    machine.stator.slot = SlotMine(W0=0.02, Zs=48)
    path = str(tmp_path / "machine.json")
    machine.save(path)
    loaded = load(path)
    assert type(loaded.stator.slot) is SlotMine and loaded.stator.slot.W0 == 0.02
    assert SlotMine.model_validate(machine.stator.slot.model_dump()) == machine.stator.slot


def test_package_class_has_priority():
    type("SlotW11", (Slot,), {"__module__": "user"})
    assert import_class("SlotW11") is SlotW11
