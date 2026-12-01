"""Parallel runs of FEMM: same results as with one worker, files and programs removed."""

from pathlib import Path
from unittest import mock

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.interfaces.femm.femm5_handler import find_femm5
from pyleecan.interfaces.femm.handlers import has_femm42
from pyleecan.magnetics import MagFEMM
from pyleecan.output import Output, OutMagFEMM
from pyleecan.simulation import InputCurrent, OPdq, Simu1

VERSIONS = [
    pytest.param(
        "4.2",
        marks=pytest.mark.skipif(not has_femm42(), reason="FEMM 4.2 is needed"),
    ),
    pytest.param(
        "5.0",
        marks=pytest.mark.skipif(find_femm5() is None, reason="FEMM 5.0 is needed"),
    ),
]


def simulation(path, nb_worker, **kwargs):
    simu = Simu1(name="parallel", machine=load_machine("Toyota_Prius"))
    simu.path_result = str(path)
    simu.input = InputCurrent(
        OP=OPdq(Id_ref=-100, Iq_ref=200, N0=2000), Nt_tot=3, Na_tot=256
    )
    # The whole machine without sliding band: no periodicity
    is_periodicity = kwargs.get("is_sliding_band", True)
    simu.mag = MagFEMM(is_periodicity_a=is_periodicity, nb_worker=nb_worker, **kwargs)
    return simu


def values(out):
    """Arrays of the results"""
    arrays = [out.mag.Tem.values, out.mag.Phi_wind["Stator-0"].values]
    arrays += [x.values for x in out.mag.B.components.values()]
    if out.mag.meshsolution is not None:
        field = out.mag.meshsolution.solution_dict["B_S"].field
        arrays += [x.values for x in field.components.values()]
    return arrays


@pytest.mark.femm
@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("is_sliding_band", [True, False])
def test_same_results(monkeypatch, tmp_path, version, is_sliding_band):
    monkeypatch.setenv("PYLEECAN_FEMM", version)
    outs = []
    for nb_worker in (1, 2):
        simu = simulation(
            tmp_path / str(nb_worker),
            nb_worker,
            is_sliding_band=is_sliding_band,
            is_get_meshsolution=is_sliding_band,
        )
        outs.append(simu.run())
    for first, second in zip(values(outs[0]), values(outs[1]), strict=True):
        # The worker starts from another solution: precision of the solver
        np.testing.assert_allclose(second, first, atol=1e-5 * np.abs(first).max())
    names = [x.name for x in (tmp_path / "2" / "Femm").iterdir()]
    assert not [x for x in names if "_1." in x or "_2." in x or "temp" in x]
    assert outs[1].mag.internal.handler_list == []


@pytest.mark.femm
@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("nb_worker", [1, 2])
def test_import_file(monkeypatch, tmp_path, version, nb_worker):
    """Without sliding band, the file given by the user is not changed"""
    monkeypatch.setenv("PYLEECAN_FEMM", version)
    first = simulation(tmp_path / "a", 1, is_sliding_band=False).run()
    path = tmp_path / "user.fem"
    (tmp_path / "a" / "Femm" / "Toyota_Prius_model.fem").rename(path)
    content = path.read_bytes()
    simu = simulation(
        tmp_path / "b",
        nb_worker,
        is_sliding_band=False,
        import_file=path.as_posix(),
        FEMM_dict_enforced=first.mag.internal.FEMM_dict,
    )
    simu.run()
    assert path.read_bytes() == content
    assert [x.name for x in tmp_path.glob("user*")] == ["user.fem"]


def run_parallel(mag, output, tmp_path, Nt, solve):
    path = tmp_path / "model.fem"
    path.touch()
    opened = []

    class Femm:
        def __init__(self):
            self.handler = mock.Mock()
            opened.append(self)

    name = "pyleecan.interfaces.femm.femm_pyleecan.femm_pyleecan"
    with (
        mock.patch(name, Femm),
        mock.patch.object(MagFEMM, "solve_FEMM", solve),
        mock.patch.object(MagFEMM, "get_path_save_fem", lambda self, out: str(path)),
    ):
        try:
            return mag.solve_FEMM_parallel(
                None, output, {}, {}, 1, Nt, np.zeros(1), None, None, np.zeros(Nt), None
            )
        finally:
            assert all(x.handler.closefemm.called for x in opened)
            assert [x.name for x in Path(tmp_path).iterdir()] == ["model.fem"]


@pytest.mark.parametrize("nb_worker, Nt", [(2, 5), (4, 3), (3, 9)])
def test_steps(tmp_path, nb_worker, Nt):
    """Each time step is solved once, the fields are in the order of the steps"""

    def solve(self, femm, output, out_dict, FEMM_dict, start_t, end_t, **kwargs):
        steps = np.arange(start_t, end_t, dtype=float)[:, None]
        return steps, steps, steps, steps, f"mesh {start_t}", {}, steps

    output = Output()
    output.mag.internal = OutMagFEMM()
    mag = MagFEMM(nb_worker=nb_worker, is_get_meshsolution=True)
    B, *_, mesh, groups, A = run_parallel(mag, output, tmp_path, Nt, solve)
    assert B[:, 0].tolist() == A[:, 0].tolist() == list(range(Nt))
    assert mesh == "mesh 0" and groups == {}


def test_error(tmp_path):
    """An error in a worker: raised, the programs are stopped and the files removed"""

    def solve(self, *args, start_t, **kwargs):
        if start_t:
            raise ValueError("step")

    with pytest.raises(ValueError, match="step"):
        run_parallel(MagFEMM(nb_worker=2), Output(), tmp_path, 4, solve)
