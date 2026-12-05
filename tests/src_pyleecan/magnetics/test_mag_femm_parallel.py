"""Parallel runs of FEMM: same results as with one worker, files and programs removed."""

from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest

from pyleecan import load_machine
from pyleecan.interfaces.femm.femm5_handler import find_femm5
from pyleecan.interfaces.femm.handlers import has_femm42
from pyleecan.machine import Skew
from pyleecan.magnetics import MagFEMM
from pyleecan.magnetics.mag_femm import _TimeSteps
from pyleecan.output import OutMagFEMM, Output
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
    """Arrays of the results."""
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
    """Without sliding band, the file given by the user is not changed."""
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
    """solve_timesteps with solve_worker replaced, FEMM not started."""
    path = tmp_path / "model.fem"
    path.touch()
    opened = []

    class Femm:
        def __init__(self):
            self.handler = mock.Mock()
            opened.append(self)

    if output.mag.internal is None:
        output.mag.internal = OutMagFEMM()
    main = Femm()  # The FEMM of the drawn machine: worker 0
    output.mag.internal.handler_list.append(main)
    name = "pyleecan.interfaces.femm.femm_pyleecan.femm_pyleecan"
    with (
        mock.patch(name, Femm),
        mock.patch.object(MagFEMM, "solve_worker", solve),
        mock.patch.object(MagFEMM, "get_path_save_fem", lambda self, out: str(path)),
        mock.patch.object(_TimeSteps, "new", lambda *args: SimpleNamespace(Rag=0.0)),
    ):
        try:
            return main, mag.solve_timesteps(
                main, output, {}, {}, 1, Nt, np.zeros(1), None, None, np.zeros(Nt)
            )
        finally:
            assert all(x.handler.closefemm.called for x in opened)
            assert [x.name for x in Path(tmp_path).iterdir()] == ["model.fem"]
            assert output.mag.internal.handler_list == []


@pytest.mark.parametrize("nb_worker, Nt", [(1, 4), (2, 5), (4, 3), (3, 9)])
def test_steps(tmp_path, nb_worker, Nt):
    """Each time step is solved once, the fields are in the order of the steps; worker 0 is
    the open FEMM, the others new ones; each on its copy of the drawn file (not changed); the
    worker of the last step moves its results next to the drawn file.
    """
    workers = {}

    def solve(self, femm, file, indices, steps, id_worker, result_ans):
        workers[id_worker] = (femm, Path(file).name, result_ans)
        Path(file).with_suffix(".ans").write_text("results")
        values = indices.astype(float)[:, None]
        return {"B": values, "A_z^{element}": values}, f"mesh {indices[0]}", {}

    mag = MagFEMM(nb_worker=nb_worker, is_get_meshsolution=True)
    main, (fields, mesh, groups) = run_parallel(mag, Output(), tmp_path, Nt, solve)
    assert list(fields) == ["B", "A_z^{element}"]
    assert fields["B"][:, 0].tolist() == fields["A_z^{element}"][:, 0].tolist()
    assert fields["B"][:, 0].tolist() == list(range(Nt))
    assert mesh == "mesh 0" and groups == {}
    used = min(nb_worker, Nt)
    assert sorted(workers) == list(range(used))
    assert workers[0][0] is main
    assert all(workers[ii][0] is not main for ii in range(1, used))
    assert [workers[ii][1] for ii in range(used)] == [
        f"model_{ii}.fem" for ii in range(used)
    ]
    last = [workers[ii][2] for ii in range(used)]
    assert last[:-1] == [None] * (used - 1) and Path(last[-1]).name == "model.ans"


@pytest.mark.parametrize("is_show_window, argument", [(False, 1), (True, 0)])
def test_show_window(tmp_path, is_show_window, argument):
    """The workers start FEMM with its window (openfemm(0)) or without (openfemm(1))."""
    workers = []

    def solve(self, femm, file, indices, steps, id_worker, result_ans):
        workers.append(femm)
        return None, None, None  # No mesh solution

    mag = MagFEMM(nb_worker=2, is_show_window=is_show_window)
    main, _ = run_parallel(mag, Output(), tmp_path, 4, solve)
    started = [femm for femm in workers if femm is not main]
    assert len(started) == 1
    started[0].handler.openfemm.assert_called_once_with(argument)


@pytest.mark.parametrize("failing", [0, 1])
def test_error(tmp_path, failing):
    """An error in a worker: raised, the programs are stopped and the files removed."""

    def solve(self, femm, file, indices, steps, id_worker, result_ans):
        if id_worker == failing:
            raise ValueError("step")

    with pytest.raises(ValueError, match="step"):
        run_parallel(MagFEMM(nb_worker=2), Output(), tmp_path, 4, solve)


def run_slices(tmp_path, nb_worker, Nt, shifts):
    """solve_slices with solve_slice replaced: (copy of MagFEMM, its angles) by slice."""
    path = tmp_path / "model.fem"
    path.write_text("drawn")
    seen = []

    def solve_slice(self, output, axes_dict, Is_val=None, Ir_val=None):
        seen.append((self.nb_worker, self.import_file))
        return {"angles": (self.angle_stator_shift, self.angle_rotor_shift)}

    mag = MagFEMM(nb_worker=nb_worker)
    with (
        mock.patch.object(MagFEMM, "solve_slice", solve_slice),
        mock.patch.object(MagFEMM, "get_path_save_fem", lambda self, out: str(path)),
    ):
        out_dicts = mag.solve_slices(Output(), {}, None, None, shifts=shifts, Nt=Nt)
    return mag, out_dicts, seen


@pytest.mark.parametrize("nb_worker, Nt", [(4, 1), (3, 2), (8, 3)])
def test_slices_together(tmp_path, nb_worker, Nt):
    """More workers than time steps: slices solved together, each on a copy of the file."""
    shifts = [(0.0, 0.1), (0.0, 0.2), (0.0, 0.3), (0.0, 0.4)]
    mag, out_dicts, seen = run_slices(tmp_path, nb_worker, Nt, shifts)
    assert [x["angles"] for x in out_dicts] == shifts  # In the order of the slices
    files = {Path(file).name for _, file in seen}
    assert files == {f"model_slice{ii}.fem" for ii in range(2, 6)}  # One copy by slice
    assert all(workers == 1 for workers, _ in seen)
    assert mag.nb_worker == nb_worker and mag.import_file is None  # Not changed
    assert (mag.angle_stator_shift, mag.angle_rotor_shift) == shifts[-1]
    assert [x.name for x in tmp_path.iterdir()] == ["model.fem"]


@pytest.mark.parametrize("nb_worker, Nt", [(1, 1), (2, 2), (4, 10)])
def test_slices_one_after_the_other(tmp_path, nb_worker, Nt):
    """As many workers as time steps or fewer: the slices one after the other, on the workers."""
    shifts = [(0.0, 0.1), (0.0, 0.2)]
    mag, out_dicts, seen = run_slices(tmp_path, nb_worker, Nt, shifts)
    assert [x["angles"] for x in out_dicts] == shifts
    assert seen == [(nb_worker, None)] * 2


@pytest.mark.femm
@pytest.mark.parametrize("version", VERSIONS)
def test_slices_same_results(monkeypatch, tmp_path, version):
    """Skew, 3 slices and 2 time steps: the same results with the slices solved together."""
    monkeypatch.setenv("PYLEECAN_FEMM", version)
    machine = load_machine("SPMSM_skew")
    machine.rotor.skew = Skew(type_skew="linear", is_step=True, rate=0.5, Nstep=3)
    outs = []
    for nb_worker in (1, 4):
        simu = Simu1(name="slices", machine=machine.model_copy(deep=True))
        simu.path_result = str(tmp_path / str(nb_worker))
        simu.input = InputCurrent(
            OP=OPdq(Id_ref=0, Iq_ref=10, N0=1200), Nt_tot=2, Na_tot=256
        )
        simu.mag = MagFEMM(
            is_periodicity_a=True, nb_worker=nb_worker, Kmesh_fineness=0.5
        )
        outs.append(simu.run())
    assert outs[1].mag.B.components["radial"].values.shape[-1] == 3  # Slices
    for first, second in zip(values(outs[0]), values(outs[1]), strict=True):
        np.testing.assert_allclose(second, first, atol=1e-5 * np.abs(first).max())
    names = [x.name for x in (tmp_path / "4" / "Femm").iterdir()]
    assert not [x for x in names if "_slice" in x]


@pytest.mark.femm
@pytest.mark.parametrize("version", VERSIONS)
def test_drawn_file_reused(monkeypatch, tmp_path, version):
    """Without sliding band, the drawn file is not replaced by the last time step (rotor
    turned): reused, it gives the same results.
    """
    monkeypatch.setenv("PYLEECAN_FEMM", version)
    first = simulation(tmp_path / "a", 1, is_sliding_band=False).run()
    path = tmp_path / "drawn.fem"
    (tmp_path / "a" / "Femm" / "Toyota_Prius_model.fem").rename(path)
    again = simulation(
        tmp_path / "b",
        1,
        is_sliding_band=False,
        import_file=path.as_posix(),
        FEMM_dict_enforced=first.mag.internal.FEMM_dict,
    ).run()
    for value, value_again in zip(values(first), values(again), strict=True):
        np.testing.assert_allclose(value_again, value, atol=1e-6 * np.abs(value).max())
