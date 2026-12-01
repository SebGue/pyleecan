"""The shape of a notch is given the lamination of the notch."""


import pytest

from pyleecan import load_machine


@pytest.mark.parametrize("name", ["Tesla_model_3", "SPMSM_LamSlotMultiWind"])
def test_notch_machine(name):
    machine = load_machine(name)
    machine.build_geometry(sym=1)
    machine.comp_masses()
    lam_list = [lam for lam in machine.get_lam_list() if lam.notch]
    assert lam_list
    for lam in lam_list:
        for notch in lam.notch:
            shape = notch.notch_shape
            assert notch.get_notch_desc_list(lam=lam)
            assert notch.comp_surface(lam=lam) == pytest.approx(
                shape.Zs * shape.comp_surface(lam=lam)
            )
