"""Flux density given to the simulation (InputFlux), without FEMM."""

import numpy as np
import pandas as pd

from pyleecan import load_machine
from pyleecan.force import ForceMT
from pyleecan.import_data import ImportMatrixVal, ImportMatrixXls
from pyleecan.simulation import InputFlux, OPdq, Simu1

N_TIME, N_ANGLE = 4, 64
TIME = np.linspace(0, 0.01, N_TIME, endpoint=False)
ANGLE = np.linspace(0, 2 * np.pi, N_ANGLE, endpoint=False)
FLUX = np.cos(4 * ANGLE[None, :] - 100 * TIME[:, None])


def run(**kwargs):
    simu = Simu1(name="test_input_flux", machine=load_machine("Toyota_Prius"))
    simu.input = InputFlux(OP=OPdq(N0=1000, Id_ref=0, Iq_ref=0), **kwargs)
    simu.force = ForceMT()
    return simu.run()


def axes():
    return {"time": ImportMatrixVal(value=TIME), "angle": ImportMatrixVal(value=ANGLE)}


def test_matrix():
    B_dict = {
        "B_{rad}": ImportMatrixVal(value=FLUX),
        "B_{circ}": ImportMatrixVal(value=0.1 * FLUX),
    }
    out = run(B_dict=B_dict, **axes())
    values = out.mag.B.components["radial"].values
    np.testing.assert_array_equal(values[..., 0], FLUX)
    force = out.force.AGSF.components["radial"].values
    expected = (1 - 0.1**2) * FLUX**2 / (2 * 4e-7 * np.pi)
    n_angle = force.shape[1]  # One period of the machine
    np.testing.assert_allclose(np.abs(force), expected[:, :n_angle])


def test_slices():
    """One import for each slice."""
    flux = [ImportMatrixVal(value=FLUX), ImportMatrixVal(value=2 * FLUX)]
    position = np.array([-0.02, 0.02])
    out = run(B_dict={"B_{rad}": flux}, slice=position, **axes())
    field = out.mag.B.components["radial"]
    assert field.values.shape == (N_TIME, N_ANGLE, 2)
    np.testing.assert_array_equal(field.axes[2].get_values(), position)
    result = field.get_along("time", "angle", "z")["B_{rad}"]
    np.testing.assert_allclose(result[..., 1], 2 * FLUX)


def test_excel(tmp_path):
    """Axes in the first row (angle) and the first column (time)."""
    path = (tmp_path / "flux.xlsx").as_posix()
    table = np.zeros((N_TIME + 1, N_ANGLE + 1))
    table[1:, 0], table[0, 1:], table[1:, 1:] = TIME, ANGLE, FLUX
    pd.DataFrame(table).to_excel(path, header=False, index=False)
    flux = ImportMatrixXls(
        file_path=path, sheet="Sheet1", axes_colrows={"time": "A", "angle": "1"}
    )
    out = run(B_dict={"B_{rad}": flux})
    np.testing.assert_allclose(out.mag.B.components["radial"].values[..., 0], FLUX)
    np.testing.assert_allclose(out.mag.axes_dict["angle"].get_values(), ANGLE)
    # Without axes in the file
    flux = ImportMatrixXls(file_path=path, sheet="Sheet1", skiprows=1, usecols="B:BM")
    out = run(B_dict={"B_{rad}": flux}, **axes())
    np.testing.assert_allclose(out.mag.B.components["radial"].values[..., 0], FLUX)


def test_enforced():
    field = run(B_dict={"B_{rad}": ImportMatrixVal(value=FLUX)}, **axes()).mag.B
    out = run(B_enforced=field, **axes())
    np.testing.assert_array_equal(out.mag.B.components["radial"].values[..., 0], FLUX)
    assert out.force.AGSF is not None
