"""Speed of pyleecan v1 and v2: the same cases on both (docs/v2/phase2_release.md, Step 10).

    python tools/benchmark/benchmark.py                      # pyleecan of the environment
    python benchmark.py --only import --json results.json    # some cases, saved
    python benchmark.py --compare v1.json v2.json            # table

v1: environment with the ``requirements.txt`` of the branch ``legacy``, run with
``PYTHONPATH=<worktree of legacy>``. The FEMM solver is replaced by analytical fields, so the
simulation cases time pyleecan only. The median of the runs is given (``--runs``): compare the
versions on the same idle computer, one after the other.
"""

import argparse
import json
import logging
import os
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout
from importlib.util import find_spec
from os import devnull
from pathlib import Path
from statistics import median
from time import perf_counter

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

IS_V1 = (
    find_spec("pyleecan.definitions") is not None
    and (Path(find_spec("pyleecan").submodule_search_locations[0]) / "Classes").is_dir()
)
MACHINE = "Toyota_Prius"


def get(name, package):
    """Class of pyleecan (v2 package, or pyleecan.Classes)."""
    if IS_V1:
        package = f"Classes.{name}"
    return getattr(__import__(f"pyleecan.{package}", fromlist=[name]), name)


def library():
    from pyleecan.definitions import DATA_DIR

    return Path(DATA_DIR) / ("Machine" if IS_V1 else "machine")


def load(path):
    if IS_V1:
        from pyleecan.Functions.load import load as function
    else:
        from pyleecan import load as function
    return function(str(path))


def machine(name=MACHINE):
    return load(library() / f"{name}.json")


# --- timing
def repeat(function, runs, minimum=0.2):
    """Median time [s] of a call: ``runs`` series of at least ``minimum`` seconds."""
    function()  # Imports, caches
    start = perf_counter()
    function()
    number = max(1, int(minimum / max(perf_counter() - start, 1e-9)))
    times = []
    for _ in range(runs):
        start = perf_counter()
        for _ in range(number):
            function()
        times.append((perf_counter() - start) / number)
    return median(times)


def new_process(code, runs):
    """Median time [s] of statements in a new process, start of Python deducted."""
    code = (
        "from time import perf_counter; start = perf_counter()\n"
        f"{code}\nprint('TIME', perf_counter() - start)"
    )
    times = []
    for _ in range(runs + 1):
        result = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True, check=False
        )
        lines = [x for x in result.stdout.splitlines() if x.startswith("TIME")]
        if not lines:  # The end of the process of a window can fail, not the code
            raise RuntimeError(result.stderr[-1000:])
        times.append(float(lines[-1].split()[1]))
    return median(times[1:])  # The first one reads the files from the disk


def import_code(*names):
    """Imports of classes: ("Simu1", "simulation")."""
    return "\n".join(
        f"from pyleecan.Classes.{name} import {name}"
        if IS_V1
        else f"from pyleecan.{package} import {name}"
        for name, package in names
    )


# --- cases
def import_slot(runs):
    return new_process(import_code(("SlotW11", "slot")), runs)


def import_machine(runs):
    path = (library() / f"{MACHINE}.json").as_posix()
    load_module = "pyleecan.Functions.load" if IS_V1 else "pyleecan"
    return new_process(f"from {load_module} import load\nload({path!r})", runs)


def import_simulation(runs):
    names = [
        ("Simu1", "simulation"),
        ("InputCurrent", "simulation"),
        ("OPdq", "simulation"),
        ("MagFEMM", "magnetics"),
        ("ForceMT", "force"),
        ("Output", "output"),
    ]
    return new_process(import_code(*names), runs)


def import_all_classes(runs):
    """Every class of pyleecan (v2 only)."""
    if IS_V1:
        raise NotImplementedError("v2 only")
    return new_process(
        "from pyleecan._core.class_info import _all_classes\n_all_classes('pyleecan')",
        runs,
    )


def class_info(runs):
    """Information on every class (field descriptions: GUI, documentation), v2 only."""
    if IS_V1:
        raise NotImplementedError("v2 only")
    return new_process(
        "from pyleecan._core.class_info import ClassInfo\nClassInfo()", runs
    )


def object_segment(runs):
    return repeat(get("Segment", "geometry"), runs)


def object_segment_points(runs):
    Segment = get("Segment", "geometry")
    return repeat(lambda: Segment(begin=1 + 0j, end=2j), runs)


def object_lam_slot_wind(runs):
    return repeat(get("LamSlotWind", "machine"), runs)


def machine_load(runs):
    return repeat(machine, runs)


def machine_load_files(runs):
    paths = sorted(library().glob("*.json"))
    return repeat(lambda: [load(path) for path in paths], runs)


def machine_save(runs):
    obj = machine()
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder) / "machine.json")
        return repeat(lambda: obj.save(path), runs)


def machine_copy(runs):
    obj = machine()
    if IS_V1:
        return repeat(obj.copy, runs)
    return repeat(lambda: obj.model_copy(deep=True), runs)


def machine_equal(runs):
    first, second = machine(), machine()
    assert first == second
    return repeat(lambda: first == second, runs)


def machine_masses(runs):
    obj = machine()
    return repeat(obj.comp_masses, runs)


def geometry_machine(runs):
    obj = machine()
    return repeat(lambda: obj.build_geometry(sym=1), runs)


def geometry_stator(runs):
    obj = machine().stator
    return repeat(lambda: obj.build_geometry(sym=1), runs)


def plot_machine(runs):
    import matplotlib.pyplot as plt

    obj = machine()

    def run():
        obj.plot(is_show_fig=False)
        plt.close("all")

    return repeat(run, runs)


def simulation(is_force, n_time=256, n_angle=2048):
    """Simulation whose flux density is analytical (the solver of FEMM is replaced)."""
    import numpy as np

    MagFEMM = get("MagFEMM", "magnetics")

    def comp_flux_airgap(self, output, axes_dict, Is_val=None, Ir_val=None):
        Angle, Time = axes_dict["angle"], axes_dict["time"]
        angle = Angle.get_values(
            is_oneperiod=self.is_periodicity_a,
            is_antiperiod=Angle.get_periodicity()[1] and self.is_periodicity_a,
        )
        time = Time.get_values(
            is_oneperiod=self.is_periodicity_t,
            is_antiperiod=Time.get_periodicity()[1] and self.is_periodicity_t,
        )
        if output.mag.internal is None:
            output.mag.internal = get("OutMagFEMM", "output")()
        phases = [name for name in output.elec.axes_dict if name.startswith("phase_")]
        label = next(name[6:] for name in phases if "Stator" in name)
        p = output.simu.machine.get_pole_pair_number()
        omega = 2 * np.pi * output.elec.OP.get_felec(p=p)
        wave = np.cos(p * angle[None, :] - omega * time[:, None])
        flux = np.cos(omega * time[:, None] + 2 * np.pi / 3 * np.arange(3)[None, :])
        return {
            "B_{rad}": wave,
            "B_{circ}": 0.1 * wave,
            "Tem": 80 + np.cos(6 * omega * time),
            "Phi_wind": {label: flux},
        }

    # Solve of a slice: solve_slice in v2, comp_flux_airgap in v1
    name = "solve_slice" if hasattr(MagFEMM, "solve_slice") else "comp_flux_airgap"
    setattr(MagFEMM, name, comp_flux_airgap)
    simu = get("Simu1", "simulation")(name="simu", machine=machine())
    simu.input = get("InputCurrent", "simulation")(
        OP=get("OPdq", "simulation")(N0=2000, Id_ref=-100, Iq_ref=200),
        Nt_tot=n_time,
        Na_tot=n_angle,
    )
    simu.mag = MagFEMM(is_periodicity_a=True, is_periodicity_t=True)
    if is_force:
        simu.force = get("ForceMT", "force")()
    return simu


def run_quiet(simu):
    with open(devnull, "w", encoding="utf-8") as null, redirect_stdout(null):
        return simu.run()


def simulation_current(runs):
    """Input only: currents, axes."""
    simu = simulation(False)
    simu.mag = None
    return repeat(lambda: run_quiet(simu), runs)


def simulation_force(runs):
    """Currents, flux density and force (analytical solver)."""
    simu = simulation(True)
    return repeat(lambda: run_quiet(simu), runs)


def simulation_eec(runs):
    """Equivalent circuit with given parameters."""
    simu = simulation(False)
    simu.mag = None
    simu.elec = get("Electrical", "electrical")(
        eec=get("EEC_PMSM", "electrical")(
            R1=0.1, Ld=1e-3, Lq=2e-3, Phid_mag=0.1, Phiq_mag=0.0, type_skin_effect=0
        )
    )
    return repeat(lambda: run_quiet(simu), runs)


def simulation_sweep(runs):
    """Multi-simulation: 20 operating points."""
    import numpy as np

    simu = simulation(True, n_time=16, n_angle=256)
    simu.var_simu = get("VarLoadCurrent", "simulation")(is_reuse_femm_file=False)
    op = np.zeros((20, 3))
    op[:, 0] = 2000
    op[:, 1] = -np.linspace(1, 100, 20)
    op[:, 2] = np.linspace(1, 200, 20)
    simu.var_simu.set_OP_array(op, "N0", "Id", "Iq")
    return repeat(lambda: run_quiet(simu), runs)


def post_fft(runs):
    """FFT of the force in time and space."""
    out = run_quiet(simulation(True))
    force = out.force.AGSF.components["radial"]
    return repeat(lambda: force.get_magnitude_along("freqs", "wavenumber"), runs)


def post_slice(runs):
    """Flux density along the air gap."""
    out = run_quiet(simulation(True))
    flux = out.mag.B.components["radial"]
    return repeat(lambda: flux.get_along("time=0", "angle{°}"), runs)


def output_save_load(runs):
    out = run_quiet(simulation(True))
    out.mag.internal = None
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder) / "output.json")

        def run():
            out.save(path)
            load(path)

        return repeat(run, runs)


GUI_CODE = """
from PySide6 import QtWidgets
app = QtWidgets.QApplication([])
{imports}
materials = load_matlib(matlib_path={matlib!r})
window = DMachineSetup(machine=load({path!r}), material_dict=materials, machine_path={folder!r})
"""

GUI_V1 = """
from pyleecan.GUI.Dialog.DMachineSetup.DMachineSetup import DMachineSetup
from pyleecan.Functions.load import load, load_matlib
"""
GUI_V2 = """
from pyleecan.gui.dialog.d_machine_setup.d_machine_setup import DMachineSetup
from pyleecan._core.io.load import load, load_matlib
"""
GUI_PAGES = """
count = window.nav_step.count() - 1
def pages():
    for row in range(count):
        window.nav_step.setCurrentRow(row)
        app.processEvents()
pages()
start = perf_counter()
pages()
"""


def gui_code():
    folder = library()
    return GUI_CODE.format(
        imports=GUI_V1 if IS_V1 else GUI_V2,
        matlib=(folder.parent / ("Material" if IS_V1 else "material")).as_posix(),
        path=(folder / f"{MACHINE}.json").as_posix(),
        folder=folder.as_posix(),
    )


def gui_start(runs):
    """Imports, materials and machine setup window with a machine."""
    return new_process(gui_code(), runs)


def gui_pages(runs):
    """Every page of the machine, one after the other (simulation page excluded)."""
    return new_process(gui_code() + GUI_PAGES, runs)


CASES = {
    function.__name__: function
    for function in (
        import_slot,
        import_machine,
        import_simulation,
        import_all_classes,
        class_info,
        object_segment,
        object_segment_points,
        object_lam_slot_wind,
        machine_load,
        machine_load_files,
        machine_save,
        machine_copy,
        machine_equal,
        machine_masses,
        geometry_machine,
        geometry_stator,
        plot_machine,
        simulation_current,
        simulation_eec,
        simulation_force,
        simulation_sweep,
        post_fft,
        post_slice,
        output_save_load,
        gui_start,
        gui_pages,
    )
}


def show(value):
    for unit, factor in (("s", 1), ("ms", 1e3), ("us", 1e6)):  # noqa: B007 (unit used after the loop)
        if value * factor >= 1:
            break
    return f"{value * factor:.3g} {unit}"


def compare(*paths):
    """Table of files of results: times, ratio of the last one to the first one."""
    results = [json.loads(Path(path).read_text(encoding="utf-8")) for path in paths]
    first, last = results[0], results[-1]
    print("| |", " | ".join(result["version"] for result in results), "| ratio |")
    print("|---" + "|---:" * (len(results) + 1) + "|")
    for name, value in first["times"].items():
        values = [result["times"].get(name) for result in results]
        if all(values):
            ratio = last["times"][name] / value
            print(f"| {name} |", " | ".join(map(show, values)), f"| {ratio:.2f} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", nargs="+", help="start of the names of the cases")
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--json", help="file of the results")
    parser.add_argument("--compare", nargs="+", help="files of results")
    args = parser.parse_args()
    if args.compare:
        return compare(*args.compare)
    import pyleecan

    logging.disable(logging.CRITICAL)

    print(f"{Path(pyleecan.__file__).parent}, Python {sys.version.split()[0]}")
    times = {}
    for name, function in CASES.items():
        if args.only and not name.startswith(tuple(args.only)):
            continue
        try:
            times[name] = function(args.runs)
            print(f"{name:25} {show(times[name])}", flush=True)
        except Exception as error:  # noqa: BLE001 (a case which fails is recorded, the others run)
            times[name] = None
            print(f"{name:25} {type(error).__name__}: {str(error)[-300:]}", flush=True)
    if args.json:
        data = {"version": "v1" if IS_V1 else "v2", "times": times}
        Path(args.json).write_text(json.dumps(data, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
