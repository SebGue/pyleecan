"""UseCaseLUTdq: look-up table of the Toyota Prius computed with FEMM, at the fidelity "fast" (2 x 2 grid); the
simulation, the grid and the comparisons without FEMM."""

import numpy as np
import pytest

from pyleecan import load
from pyleecan.loss import Loss
from pyleecan.magnetics import MagElmer, MagFEMM
from pyleecan.output import LUTdq
from pyleecan.simulation import InputCurrent, VarLoadCurrent
from pyleecan.use_case import Reference, UseCaseLUTdq

USE_CASE = UseCaseLUTdq(
    name="Toyota_Prius_LUT",
    description="Flux linkages, inductances and torque of the Toyota Prius on a grid of dq currents",
    machines=["Toyota_Prius"],
    Id_min=-200,
    Id_max=0,
    n_Id=5,
    Iq_min=0,
    Iq_max=200,
    n_Iq=5,
    Nt_tot=120,
    Na_tot=2048,
    nb_worker=4,
    fast={
        "Id_min": -50,
        "n_Id": 2,
        "Iq_max": 100,
        "n_Iq": 2,
        "Nt_tot": 16,
        "Na_tot": 1024,
        "Kmesh_fineness": 0.5,
    },
    results={"N_simu": "simu.var_simu.nb_simu"},
    references=[
        Reference(
            name="grid.Tem_av.0.1",
            value=230.7,
            rtol=0.03,
            fidelity="fast",
            source="FEMM 5.0, Id = -50 A, Iq = 100 A (as test_mag_lut)",
        )
    ],
)
"""Look-up table: 5 x 5 grid at "full", 2 x 2 at "fast\""""


@pytest.mark.femm
def test_fast(tmp_path):
    """The table with the outputs of its simulations, its grid, saved and loaded."""
    case = USE_CASE.model_copy(update={"save_path": str(tmp_path / "LUT.json")})
    result = case(fidelity="fast")
    result.check()
    assert isinstance(result.output, LUTdq) and len(result.output.output_list) == 4
    grid = result.values["grid"]
    assert isinstance(grid, LUTdq) and grid.Tem_av.shape == (2, 2)
    assert grid.output_list == []  # Reduced to its grid
    assert result.values["N_simu"] == 4
    assert USE_CASE.n_Id == 5  # The definition unchanged
    LUT = load(tmp_path / "LUT_fast.json")
    assert isinstance(LUT, LUTdq)
    np.testing.assert_allclose(LUT.Tem_av, grid.Tem_av)


def test_get_simu():
    """The simulation of the grid: InputCurrent, the magnetic model, VarLoadCurrent with every (Id, Iq) at N0, all
    the outputs kept."""
    simu = USE_CASE.get_simu()
    assert isinstance(simu.input, InputCurrent) and simu.input.Nt_tot == 120
    assert isinstance(simu.mag, MagFEMM) and simu.mag.nb_worker == 4
    assert simu.mag.is_periodicity_a and not simu.mag.is_get_meshsolution
    assert simu.loss is None and simu.elec is None
    assert isinstance(simu.var_simu, VarLoadCurrent)
    assert simu.var_simu.is_keep_all_output
    OP = simu.var_simu.get_OP_array("N0", "Id", "Iq")
    assert OP.shape == (25, 3) and np.all(OP[:, 0] == 1000)
    assert set(OP[:, 1]) == set(np.linspace(-200, 0, 5))
    assert set(OP[:, 2]) == set(np.linspace(0, 200, 5))
    assert USE_CASE.get_variants() == []


def test_currents():
    """The currents of an axis: their values, or their bounds and number."""
    case = UseCaseLUTdq(Id=np.array([-10.0, 0]), Iq_min=0, Iq_max=10, n_Iq=3)
    Id, Iq = case.get_currents()
    np.testing.assert_array_equal(Id, [-10, 0])
    np.testing.assert_array_equal(Iq, [0, 5, 10])
    with pytest.raises(ValueError, match="give Id, or Id_min, Id_max and n_Id"):
        UseCaseLUTdq(Iq=np.zeros(1)).get_currents()
    with pytest.raises(ValueError, match="give one or the other"):
        UseCaseLUTdq(Id=np.zeros(1), n_Id=2, Iq=np.zeros(1)).get_currents()


def test_magnetic_models():
    """Several magnetic models: an axis of comparison, each model with the settings of the use case."""
    case = USE_CASE.model_copy(update={"magnetic_models": ["MagFEMM", "MagElmer"]})
    axes = case.get_axes()
    assert list(axes) == ["magnetics"]
    mag = axes["magnetics"]["MagElmer"]["mag"]
    assert isinstance(mag, MagElmer) and mag.nb_worker == 4
    assert case.get_variants() == ["MagFEMM", "MagElmer"]
    with pytest.raises(ValueError, match="given twice"):
        USE_CASE.model_copy(
            update={"magnetic_models": ["MagFEMM", "MagFEMM"]}
        ).get_axes()


def test_loss():
    """A loss model computed at each operating point of the grid."""
    case = USE_CASE.model_copy(update={"loss": Loss(Tsta=100)})
    simu = case.get_simu()
    assert isinstance(simu.loss, Loss) and simu.loss is not case.loss
