"""LUTdqGrid: grid of a LUTdq, inductances, interpolation, files (a linear machine: exact values)"""

import numpy as np
import pytest

from pyleecan import load
from pyleecan.electrical import EEC_PMSM, Electrical
from pyleecan.output import LUTdq, LUTdqGrid
from pyleecan.simulation import DataKeeper, Simu1, VarLoadCurrent

LD, LQ, PHIM = 1e-3, 2e-3, 0.1
"""Inductances [H] and magnet flux linkage [Wb] of the linear machine"""
ID = np.array([-100.0, -50.0, 0.0, 50.0])
IQ = np.array([0.0, 100.0, 200.0])
"""Currents of the grid [Arms]"""


def linear_LUTdq(Id, Iq):
    """LUTdq of a linear machine at the operating points (Id, Iq), in the order given"""
    simu = Simu1(elec=Electrical(eec=EEC_PMSM(Phid_mag=PHIM, Phiq_mag=0)))
    simu.var_simu = VarLoadCurrent()
    OP = np.column_stack([np.full(Id.size, 1000.0), Id, Iq])
    simu.var_simu.set_OP_array(OP, "N0", "Id", "Iq", simu=simu)
    phid, phiq = PHIM + LD * Id, LQ * Iq
    LUT = LUTdq(simu=simu, Phi_dqh_mean=np.column_stack([phid, phiq, 0 * Id]))
    LUT.xoutput_dict = {
        "Tem_av": DataKeeper(symbol="Tem_av", result=list(phid * Iq - phiq * Id)),
        "Tem_rip_pp": DataKeeper(symbol="Tem_rip_pp", result=list(0.1 * Iq)),
    }
    return LUT


@pytest.fixture
def grid():
    Id, Iq = np.meshgrid(ID, IQ, indexing="ij")
    # Not in the order of the grid
    order = np.random.default_rng(0).permutation(Id.size)
    grid = LUTdqGrid()
    grid.set_from_LUTdq(linear_LUTdq(Id.ravel()[order], Iq.ravel()[order]))
    return grid


def test_set_from_LUTdq(grid):
    """Currents sorted, values on the grid, inductances of the linear machine (zero currents included)"""
    Id, Iq = np.meshgrid(ID, IQ, indexing="ij")
    assert np.array_equal(grid.Id, ID) and np.array_equal(grid.Iq, IQ)
    assert grid.phidm == pytest.approx(PHIM)
    np.testing.assert_allclose(grid.phid, PHIM + LD * Id)
    np.testing.assert_allclose(grid.phiq, LQ * Iq)
    np.testing.assert_allclose(grid.Tem_av, grid.phid * Iq - grid.phiq * Id)
    np.testing.assert_allclose(grid.Tem_rip_pp, 0.1 * Iq)
    for name, L in [("Lds", LD), ("Ldi", LD), ("Lqs", LQ), ("Lqi", LQ)]:
        np.testing.assert_allclose(getattr(grid, name), L, err_msg=name)
    assert grid.simu.var_simu is not None  # The simulation which computed the table


def test_secant_at_zero_current():
    """At a zero current, the secant inductance is the mean of the neighbouring ones (one at an end)"""
    Id, Iq = np.meshgrid([-100.0, 0.0, 100.0], [0.0, 100.0], indexing="ij")
    LUT = linear_LUTdq(Id.ravel(), Iq.ravel())
    # Saturation along d
    LUT.Phi_dqh_mean[:, 0] = PHIM + LD * Id.ravel() + 1e-7 * Id.ravel() ** 2
    grid = LUTdqGrid()
    grid.set_from_LUTdq(LUT)
    np.testing.assert_allclose(grid.Lds[:, 0], [LD - 1e-5, LD, LD + 1e-5])
    np.testing.assert_allclose(grid.Lqs[:, 0], LQ)  # Iq = 0 at the end: the next value


def test_not_a_grid():
    with pytest.raises(ValueError, match="not a grid"):
        LUTdqGrid().set_from_LUTdq(
            linear_LUTdq(np.array([0.0, -50, -50]), np.array([0.0, 0, 100]))
        )


def test_interp(grid):
    assert grid.interp("phid", -75, 150) == pytest.approx(PHIM - 75 * LD)
    values = grid.interp("phiq", np.array([0.0, 10.0]), np.array([50.0, 150.0]))
    np.testing.assert_allclose(values, LQ * np.array([50.0, 150.0]))
    assert np.isnan(grid.interp("Lds", -200, 0))  # Out of the grid
    with pytest.raises(ValueError, match="not a quantity of the grid"):
        grid.interp("Phid", 0, 0)


def test_save_load(grid, tmp_path):
    grid.save(tmp_path / "grid.json")
    assert load(tmp_path / "grid.json") == grid


def test_load_v1():
    """A table saved by v1: its interpolants (never saved, None) are ignored"""
    data = {
        "__class__": "LUTdqGrid",
        "Id": [0.0, 1.0],
        "phid_interp": None,
        "Tem_av_interp": None,
    }
    grid = load(data)
    assert isinstance(grid, LUTdqGrid) and list(grid.Id) == [0.0, 1.0]


def test_interp_empty_grid():
    """A grid not set yet says what to do"""
    with pytest.raises(ValueError, match="set_from_LUTdq"):
        LUTdqGrid().interp("Tem_av", 0, 0)
