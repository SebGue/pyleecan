"""LUTdq: grid of the table, inductances, interpolation, files (a linear machine: exact values)."""

import numpy as np
import pytest

from pyleecan import load, load_machine
from pyleecan.electrical import EEC_PMSM, Electrical
from pyleecan.output import LUTdq
from pyleecan.output.lut_dq import _search_grid
from pyleecan.simulation import DataKeeper, Simu1, VarLoadCurrent

LD, LQ, PHIM = 1e-3, 2e-3, 0.1
"""Inductances [H] and magnet flux linkage [Wb] of the linear machine"""
ID = np.array([-100.0, -50.0, 0.0, 50.0])
IQ = np.array([0.0, 100.0, 200.0])
"""Currents of the grid [Arms]"""


def linear_LUTdq(Id, Iq):
    """LUTdq of a linear machine at the operating points (Id, Iq), in the order given: the flux linkages and
    torques of its simulations (without their outputs).
    """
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
def LUT():
    Id, Iq = np.meshgrid(ID, IQ, indexing="ij")
    # Not in the order of the grid
    order = np.random.default_rng(0).permutation(Id.size)
    LUT = linear_LUTdq(Id.ravel()[order], Iq.ravel()[order])
    LUT.comp_grid()
    return LUT


def test_comp_grid(LUT):
    """Currents sorted, values on the grid, inductances of the linear machine (zero currents included)."""
    Id, Iq = np.meshgrid(ID, IQ, indexing="ij")
    assert np.array_equal(LUT.Id, ID) and np.array_equal(LUT.Iq, IQ)
    assert LUT.phidm == pytest.approx(PHIM)
    np.testing.assert_allclose(LUT.phid, PHIM + LD * Id)
    np.testing.assert_allclose(LUT.phiq, LQ * Iq)
    np.testing.assert_allclose(LUT.Tem_av, LUT.phid * Iq - LUT.phiq * Id)
    np.testing.assert_allclose(LUT.Tem_rip_pp, 0.1 * Iq)
    for name, L in [("Lds", LD), ("Ldi", LD), ("Lqs", LQ), ("Lqi", LQ)]:
        np.testing.assert_allclose(getattr(LUT, name), L, err_msg=name)


def test_secant_at_zero_current():
    """At a zero current, the secant inductance is the mean of the neighbouring ones (one at an end)."""
    Id, Iq = np.meshgrid([-100.0, 0.0, 100.0], [0.0, 100.0], indexing="ij")
    LUT = linear_LUTdq(Id.ravel(), Iq.ravel())
    # Saturation along d
    LUT.Phi_dqh_mean[:, 0] = PHIM + LD * Id.ravel() + 1e-7 * Id.ravel() ** 2
    LUT.comp_grid()
    np.testing.assert_allclose(LUT.Lds[:, 0], [LD - 1e-5, LD, LD + 1e-5])
    np.testing.assert_allclose(LUT.Lqs[:, 0], LQ)  # Iq = 0 at the end: the next value


def test_single_current():
    """A single d-axis current: interpolation along q, at that current only."""
    LUT = linear_LUTdq(np.zeros(3), IQ)
    assert LUT.interp("phiq", 0, 150) == pytest.approx(150 * LQ)
    assert np.isnan(LUT.interp("phiq", -10, 150))
    np.testing.assert_allclose(LUT.Lqi, LQ)
    assert np.all(np.isnan(LUT.Lds))  # No d-axis current: no d-axis inductance


def test_not_a_grid():
    """Operating points which are not a rectangular grid (a cross, a point twice and one missing)."""
    with pytest.raises(ValueError, match="not a grid"):
        linear_LUTdq(np.array([0.0, -50, 0]), np.array([0.0, 0, 100])).comp_grid()
    with pytest.raises(ValueError, match=r"each \(Id, Iq\) once"):
        linear_LUTdq(
            np.array([0.0, 0, -50, -50]), np.array([0.0, 0, 0, 100])
        ).comp_grid()


def test_no_torque():
    """A table without the torque of its simulations: no torque on its grid."""
    LUT = linear_LUTdq(np.array([0.0, 0, -100, -100]), np.array([0.0, 100, 0, 100]))
    LUT.xoutput_dict = {}
    assert LUT.interp("phid", -50, 50) == pytest.approx(PHIM - 50 * LD)
    with pytest.raises(ValueError, match="no Tem_av values"):
        LUT.interp("Tem_av", 0, 0)


def test_interp(LUT):
    assert LUT.interp("phid", -75, 150) == pytest.approx(PHIM - 75 * LD)
    values = LUT.interp("phiq", np.array([0.0, 10.0]), np.array([50.0, 150.0]))
    np.testing.assert_allclose(values, LQ * np.array([50.0, 150.0]))
    assert np.isnan(LUT.interp("Lds", -200, 0))  # Out of the grid
    with pytest.raises(ValueError, match="not a quantity of the grid"):
        LUT.interp("Phid", 0, 0)


def test_interp_computes_grid():
    """The grid is computed from the simulations of the table when it is first needed."""
    LUT = linear_LUTdq(np.array([0.0, 0, -100, -100]), np.array([0.0, 100, 0, 100]))
    assert LUT.Id is None
    # Torque of the linear machine: bilinear, exact on the grid
    assert LUT.interp("Tem_av", -50, 50) == pytest.approx(
        (PHIM - 50 * LD) * 50 + 50 * LQ * 50
    )
    assert np.array_equal(LUT.Id, [-100, 0])


def test_get_grid(LUT):
    """The table reduced to its grid: the simulation and the grid, without the outputs."""
    grid = LUT.get_grid()
    assert grid.output_list == [] and grid.xoutput_dict == {}
    np.testing.assert_allclose(grid.Ldi, LUT.Ldi)
    assert grid.simu.var_simu is not None  # The simulation which computed the table
    assert grid.interp("phid", -75, 150) == pytest.approx(PHIM - 75 * LD)


def test_get_grid_values(LUT):
    """Values of the operating points on the grid, as the quantities of the grid."""
    values_OP = np.array(LUT.xoutput_dict["Tem_av"].result)
    np.testing.assert_allclose(LUT.get_grid_values(values_OP), LUT.Tem_av)


def test_save_load(LUT, tmp_path):
    grid = LUT.get_grid()
    grid.save(tmp_path / "grid.json")
    assert load(tmp_path / "grid.json") == grid


def test_interp_empty_table():
    """A table without grid nor simulation says what to do."""
    with pytest.raises(ValueError, match="run its simulation first"):
        LUTdq().interp("Tem_av", 0, 0)


@pytest.fixture
def LUT_Prius(LUT):
    """The table of the linear machine with the 3 phases and 4 pole pairs of the Toyota Prius."""
    LUT.simu.machine = load_machine("Toyota_Prius")
    return LUT


def test_comp_MTPA(LUT_Prius):
    """Maximum torque at 100 A (voltage not limiting), the one of the linear machine: Id = -50 A, Iq = 86.6 A
    (dT/dId = 0 on the circle: Id = (PHIM - sqrt(PHIM^2 + 8 (LQ - LD)^2 I^2)) / (4 (LQ - LD))).
    """
    out = LUT_Prius.comp_MTPA(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100, n_interp=40)
    Id, Iq = -50, np.sqrt(100**2 - 50**2)
    expected = 3 * 4 * ((PHIM + LD * Id) * Iq - LQ * Iq * Id)
    assert out["Tem_av"] == pytest.approx(expected, rel=1e-6)
    assert np.hypot(out["Id"], out["Iq"]) <= 100
    assert out["Phid"] == pytest.approx(PHIM + LD * out["Id"])
    assert out["Phiq"] == pytest.approx(LQ * out["Iq"])


def test_comp_MTPA_voltage_limit(LUT_Prius):
    """A voltage limit lower than the voltage of the maximum torque: a lower torque, the voltage kept."""
    free = LUT_Prius.comp_MTPA(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100)
    U_free = np.hypot(free["Ud"], free["Uq"])
    out = LUT_Prius.comp_MTPA(N0=1000, Rs=0.05, Urms_max=0.8 * U_free, Irms_max=100)
    assert np.hypot(out["Ud"], out["Uq"]) <= 0.8 * U_free
    assert out["Tem_av"] < free["Tem_av"]


def mtpa_Id(current):
    """Id of the MTPA of the linear machine at a current magnitude (dT/dId = 0 on the circle)."""
    return (PHIM - np.sqrt(PHIM**2 + 8 * (LQ - LD) ** 2 * current**2)) / (4 * (LQ - LD))


@pytest.mark.parametrize("interp_method", ["linear", "spline"])
def test_comp_MTPA_load_rate(LUT_Prius, interp_method):
    """Below full load: the torque asked (a fraction of the maximum torque) at the lowest current, on the MTPA
    curve; the linear and spline interpolations of a linear machine give the same point.
    """
    kwargs = dict(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100, interp_method=interp_method)
    full = LUT_Prius.comp_MTPA(**kwargs)
    half = LUT_Prius.comp_MTPA(**kwargs, load_rate=0.5)
    assert half["Tem_av"] == pytest.approx(0.5 * full["Tem_av"], rel=1e-6)
    current = np.hypot(half["Id"], half["Iq"])
    assert half["Id"] == pytest.approx(mtpa_Id(current), abs=1e-3)
    # The torque objective without losses in the table: the efficiency one gives the same point
    best = LUT_Prius.comp_MTPA(**kwargs, load_rate=0.5, objective="efficiency")
    assert best["Id"] == pytest.approx(half["Id"], abs=1e-3)
    assert best["Iq"] == pytest.approx(half["Iq"], abs=1e-3)


def test_comp_MTPA_no_load(LUT_Prius):
    """No torque: no current below the voltage limit; above it, the d-axis current which keeps the voltage (field
    weakening), still no torque.
    """
    out = LUT_Prius.comp_MTPA(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100, load_rate=0)
    assert np.hypot(out["Id"], out["Iq"]) == pytest.approx(0, abs=1e-6)
    ws = 2 * np.pi * 1000 / 60 * 4
    Urms_max = 0.8 * ws * PHIM  # Below the back-EMF
    out = LUT_Prius.comp_MTPA(N0=1000, Rs=0.05, Urms_max=Urms_max, Irms_max=100, load_rate=0)
    assert out["Tem_av"] == pytest.approx(0, abs=1e-6)
    assert np.hypot(out["Ud"], out["Uq"]) <= Urms_max
    assert out["Iq"] == pytest.approx(0, abs=1e-6)
    assert out["Id"] < 0


def test_comp_MTPA_options(LUT_Prius):
    kwargs = dict(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100)
    with pytest.raises(ValueError, match="interp_method"):
        LUT_Prius.comp_MTPA(**kwargs, interp_method="cubic")
    with pytest.raises(ValueError, match="objective"):
        LUT_Prius.comp_MTPA(**kwargs, objective="power")
    with pytest.raises(ValueError, match="load_rate"):
        LUT_Prius.comp_MTPA(**kwargs, load_rate=1.5)


def test_comp_power(LUT_Prius):
    """An output power reached within the limits, the torque from it."""
    out = LUT_Prius.comp_power(
        N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100, Pem_av_ref=5000, n_interp=40
    )
    assert out["P_out"] == pytest.approx(5000, rel=1e-2)
    assert out["Tem_av"] == pytest.approx(out["P_out"] / (2 * np.pi * 1000 / 60))
    assert np.hypot(out["Id"], out["Iq"]) <= 100
    with pytest.raises(ValueError, match="Give the power asked"):
        LUT_Prius.comp_power(N0=1000, Rs=0.05, Urms_max=1e4, Irms_max=100)


def test_search_grid():
    """Bounds of the currents of the table, n_interp shared in proportion to its currents."""
    LUT = LUTdq(Id=np.linspace(-200, 0, 5), Iq=np.linspace(0, 300, 15))
    assert _search_grid(LUT, 100) == (-200, 0, 0, 300, 25, 75)
    # A single current along an axis: kept
    LUT = LUTdq(Id=np.zeros(1), Iq=np.linspace(0, 300, 15))
    assert _search_grid(LUT, 100)[4:] == (1, 93)
