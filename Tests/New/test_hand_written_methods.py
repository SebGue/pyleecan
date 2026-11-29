"""Methods added by hand to the frozen Methods_new (HAND_WRITTEN_METHODS).

HoleMLSRPM.comp_surface_magnet_id: the HoleMag magnet totals called it, the
legacy class did not define it (AttributeError in comp_masses of LSRPM_001).
"""

from os.path import join

import pytest

from pyleecan.definitions import DATA_DIR

from pyleecan.Functions_pydantic.load import load


def test_hole_mlsrpm_magnet_totals():
    machine = load(join(DATA_DIR, "Machine", "LSRPM_001.json"))
    lam = machine.rotor
    hole = lam.hole[0]
    S = hole.comp_surface_magnet(lam=lam)
    assert S > 0
    assert hole.comp_surface_magnet_id(0, lam=lam) == pytest.approx(S)
    assert hole.comp_surface_magnet_id(1, lam=lam) == 0
    assert hole.comp_surface_magnets(lam=lam) == pytest.approx(S)
    assert hole.comp_volume_magnets(lam=lam) == pytest.approx(
        hole.comp_volume_magnet(lam=lam)
    )
    M_dict = machine.comp_masses()
    assert M_dict["Rotor-0"]["Mmag"] > 0
