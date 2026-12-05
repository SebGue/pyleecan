"""Pyleecan methods on FEMM (without FEMM): air gap flux, boundary conditions."""

from unittest import mock

import numpy as np
import pytest

from pyleecan.interfaces.femm import femm5_handler
from pyleecan.interfaces.femm.femm5_handler import _FEMM5Handler
from pyleecan.interfaces.femm.femm_pyleecan import femm_pyleecan
from pyleecan.machine.utils.labels import YSML_LAB, YSMR_LAB


def test_airgap_flux():
    """More angles than in a command (FEMM 5.0)."""
    number = femm5_handler.BLOCK_SIZE + 3
    handler = _FEMM5Handler()
    sent = []

    def call_array(command, size):
        sent.append(command)
        rows = command.split("(", 2)[2].split(")")[0].count(",")
        return np.full((rows, size), len(sent))

    with mock.patch.object(handler, "call_array", call_array):
        femm_object = femm_pyleecan(handler)
        values = femm_object.read_airgap_flux("bc_ag2", np.linspace(0, 90, number), "")
    assert values.shape == (number, 2) and len(sent) == 2
    assert values[-1, 0] == 2 and 'mo_getgapb("bc_ag2",a)' in sent[0]


@pytest.mark.parametrize("sym", [1, 2])
def test_femm_boundary_magnet(sym):
    """Yoke side of the magnets: no condition without symmetry."""
    femm = femm_pyleecan(handler=mock.Mock())
    BC_dict = {"sym": sym, "is_antiper": True}
    label = "Rotor-0_" + YSMR_LAB + "-1"
    femm.create_boundary_conditions(label, BC_dict)
    expected = "None" if sym == 1 else "bc_ys_r0_M1"
    assert BC_dict[label] == BC_dict["Rotor-0_" + YSML_LAB + "-1"] == expected
    assert femm.handler.mi_addboundprop.called == (sym != 1)
