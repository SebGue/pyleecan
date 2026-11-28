"""Backend comparison (PLAN.md Step 18): micro benchmarks of the class
implementations on the same scenarios.

Not a test module (not collected by pytest). Run from the repository root:

    MPLBACKEND=Agg uv run python -m Tests.New.Benchmark.benchmark_backends

Each backend is timed in its own subprocess (no shared import cache),
started from the file path: importing the ``Tests`` package loads PySide6,
whose import hook slows down every import statement run by the code timed.
``legacy`` (the CSV-generated classes, reference), ``dataclass``
(``Classes_new`` + dacite) and ``pydantic`` (``Classes_pydantic``). The
result is a Markdown table on stdout (median of the repeats, in
microseconds per call unless stated).

    ... benchmark_backends --methods

times the method calls of two machines and electrical simulations without
FEMM instead (milliseconds per call).

    ... benchmark_backends --gui

runs the same scripted machine setup with each GUI (legacy ``GUI``,
``GUI_new``, ``GUI_pydantic``, Qt offscreen): times and behaviour.
"""

import json
import statistics
import subprocess
import sys
import timeit

BACKENDS = {
    "legacy": ("pyleecan.Classes", "pyleecan.Functions.load"),
    "dataclass": ("pyleecan.Classes_new", "pyleecan.Functions_new.load"),
    "pydantic": ("pyleecan.Classes_pydantic", "pyleecan.Functions_pydantic.load"),
}
MACHINES = ("Toyota_Prius", "IPMSM_B", "SCIM_006", "SPMSM_001", "Railway_Traction")
REPEAT = 5


def _time(stmt, number, repeat=REPEAT):
    """Median time of one call [us]."""
    times = timeit.repeat(stmt, number=number, repeat=repeat)
    return statistics.median(times) / number * 1e6


def run_backend(name):
    """Timings of one backend (run in its own process)."""
    import importlib
    import time
    from os.path import join

    from pyleecan.definitions import DATA_DIR

    t0 = time.perf_counter()
    package, load_module = BACKENDS[name]
    load = importlib.import_module(load_module).load
    if name == "legacy":
        Segment = importlib.import_module(package + ".Segment").Segment
        LamSlotWind = importlib.import_module(package + ".LamSlotWind").LamSlotWind
    else:
        Segment = importlib.import_module(package + ".geometry.segment").Segment
        LamSlotWind = importlib.import_module(
            package + ".machine.lam_slot_wind"
        ).LamSlotWind
    results = {"import [ms]": (time.perf_counter() - t0) * 1e3}

    results["Segment()"] = _time(lambda: Segment(begin=0, end=1j), 2000)
    results["LamSlotWind()"] = _time(lambda: LamSlotWind(), 200)
    seg = Segment(begin=0, end=1j)

    def assign_valid():
        seg.begin = 1 + 1j

    results["valid assignment"] = _time(assign_valid, 20000)
    lam = LamSlotWind()

    def assign_invalid():
        try:
            lam.Rint = -1.0  # below the minimum
        except Exception:
            pass

    results["invalid assignment"] = _time(assign_invalid, 2000)

    machines = {}
    for machine_name in MACHINES:
        path = join(DATA_DIR, "Machine", machine_name + ".json")
        t0 = time.perf_counter()
        machines[machine_name] = load(path)
        results[f"load {machine_name} [ms]"] = (time.perf_counter() - t0) * 1e3
    prius = machines["Toyota_Prius"]
    if name == "legacy":
        dump = lambda: prius.as_dict()  # noqa: E731
        data = prius.as_dict()
        validate = lambda: type(prius)(init_dict=data)  # noqa: E731
        copy = lambda: prius.copy()  # noqa: E731
    else:
        dump = lambda: prius.model_dump()  # noqa: E731
        data = prius.model_dump()
        validate = lambda: type(prius).model_validate(data)  # noqa: E731
        copy = lambda: prius.model_copy(deep=True)  # noqa: E731
    results["dump Prius"] = _time(dump, 20)
    results["validate Prius"] = _time(validate, 20)
    results["copy Prius"] = _time(copy, 20)
    other = copy()
    results["== Prius"] = _time(lambda: prius == other, 20)
    # The new backends pass the lamination (pydantic has no parent links since
    # Phase 2), legacy reads its parent
    lam = {} if name == "legacy" else {"lam": prius.stator}
    results["comp_surface (stator slot)"] = _time(
        lambda: prius.stator.slot.comp_surface(**lam), 200
    )
    return results


def run_files(name):
    """Load and save of every machine file of Data/Machine, memory (run in its
    own process): total times [ms], peak memory of the loaded machines [MB]."""
    import importlib
    import tempfile
    import time
    import tracemalloc
    from os import listdir
    from os.path import join

    from pyleecan.definitions import DATA_DIR

    load = importlib.import_module(BACKENDS[name][1]).load
    folder = join(DATA_DIR, "Machine")
    files = sorted(f for f in listdir(folder) if f.endswith(".json"))
    load(join(folder, files[0]))  # Class imports out of the timing
    # Timing without tracemalloc (it slows the Python code down, unevenly
    # between the backends), then the memory in a second, traced pass
    t0 = time.perf_counter()
    machines = {}
    failed = []
    for file_name in files:
        try:
            machines[file_name] = load(join(folder, file_name))
        except Exception as error:  # Reported, not timed again
            failed.append(f"{file_name}: {type(error).__name__}")
    load_time = (time.perf_counter() - t0) * 1e3
    machines.clear()
    tracemalloc.start()
    for file_name in files:
        try:
            machines[file_name] = load(join(folder, file_name))
        except Exception:  # Already reported
            pass
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    with tempfile.TemporaryDirectory() as tmp:
        t0 = time.perf_counter()
        for file_name, machine in machines.items():
            try:
                machine.save(join(tmp, file_name))
            except Exception as error:
                failed.append(f"save {file_name}: {type(error).__name__}")
        save_time = (time.perf_counter() - t0) * 1e3
    return {
        f"load {len(files)} files [ms]": load_time,
        "save [ms]": save_time,
        "loaded machines, peak [MB]": peak / 2**20,
        "failures": len(failed),
        "failed": failed,
    }


def _classes(name, *paths):
    """Classes of a backend: paths as (sub-package module, class name), the
    legacy package being flat."""
    import importlib

    package = BACKENDS[name][0]
    classes = []
    for module, class_name in paths:
        if name == "legacy":
            module_path = f"{package}.{class_name}"
        else:
            module_path = f"{package}.{module}"
        classes.append(getattr(importlib.import_module(module_path), class_name))
    return classes


def run_methods(name):
    """Method calls and simulations without FEMM (run in its own process):
    median time of one call [ms]. The new backends pass the containers
    (no parent fallback), legacy reads its parents."""
    import importlib
    import logging
    from os.path import join

    from pyleecan.definitions import DATA_DIR

    logging.disable(logging.INFO)  # Simulation logs out of the timing
    load = importlib.import_module(BACKENDS[name][1]).load
    is_legacy = name == "legacy"
    results = {}
    for machine_name in ("Toyota_Prius", "SCIM_006"):
        machine = load(join(DATA_DIR, "Machine", machine_name + ".json"))
        stator = machine.stator
        lam = {} if is_legacy else {"lam": stator}
        on_machine = {} if is_legacy else {"machine": machine}
        scenarios = {
            "build_geometry": lambda: machine.build_geometry(sym=1),
            "comp_masses": machine.comp_masses,
            "comp_periodicity_spatial": machine.comp_periodicity_spatial,
            "winding matrix": lambda: stator.winding.comp_connection_mat(**lam),
            "comp_mmf_unit": lambda: stator.comp_mmf_unit(Na=1024, Nt=64, **on_machine),
            "slot comp_surface_active": lambda: stator.slot.comp_surface_active(**lam),
        }
        for label, call in scenarios.items():
            call()  # First call out of the timing (imports, caches)
            number = 3 if label in ("build_geometry", "comp_mmf_unit") else 10
            results[f"{machine_name} {label}"] = _time(call, number, repeat=3) / 1e3

    # Electrical simulation of the Prius with an equivalent circuit (no FEMM)
    EEC_PMSM, Electrical, ImportGenPWM, InputVoltage, OPdq, Simu1 = _classes(
        name,
        ("electrical.eec_pmsm", "EEC_PMSM"),
        ("electrical.electrical", "Electrical"),
        ("import_data.import_gen_pwm", "ImportGenPWM"),
        ("simulation.input_voltage", "InputVoltage"),
        ("simulation.op_dq", "OPdq"),
        ("simulation.simu_1", "Simu1"),
    )
    prius = load(join(DATA_DIR, "Machine", "Toyota_Prius.json"))

    def simulation(is_pwm):
        simu = Simu1(name="benchmark_elec", machine=prius.copy())
        simu.input = InputVoltage(
            OP=OPdq(N0=1000, Ud_ref=50, Uq_ref=100),
            Na_tot=2048,
            Nt_tot=2048,
            PWM=ImportGenPWM(fmax=40000, fswi=5000, Vdc1=500, typePWM=8, U0=50)
            if is_pwm
            else None,
        )
        simu.elec = Electrical(
            eec=EEC_PMSM(Ld=0.0005, Lq=0.001, Phid_mag=0.1, Phiq_mag=0),
            freq_max=20000,
        )
        return simu.run()

    for label, is_pwm in (("simulation elec (EEC)", False), ("simulation elec (EEC, PWM)", True)):
        simulation(is_pwm)
        results[label] = _time(lambda: simulation(is_pwm), 1, repeat=3) / 1e3
    return results


GUI_PACKAGES = {
    "legacy": "pyleecan.GUI",
    "dataclass": "pyleecan.GUI_new",
    "pydantic": "pyleecan.GUI_pydantic",
}


def run_gui(name):
    """Scripted machine setup with the GUI of a backend (run in its own
    process, Qt offscreen): open the Toyota_Prius, visit every page, edit a
    lamination and a slot field (one invalid value), save. Times [ms] and
    the observed behaviour (fields of the saved file, errors reported)."""
    import hashlib
    import importlib
    import logging
    import os
    import tempfile
    import time
    from os.path import join
    from unittest import mock

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets
    from PySide6.QtTest import QTest

    from pyleecan.definitions import DATA_DIR

    logging.disable(logging.INFO)
    t0 = time.perf_counter()
    gui = GUI_PACKAGES[name]
    load_module = importlib.import_module(BACKENDS[name][1])
    DMachineSetup = importlib.import_module(
        gui + ".Dialog.DMachineSetup.DMachineSetup"
    ).DMachineSetup
    SMachineDimension = importlib.import_module(
        gui + ".Dialog.DMachineSetup.SMachineDimension.SMachineDimension"
    ).SMachineDimension
    SWSlot = importlib.import_module(gui + ".Dialog.DMachineSetup.SWSlot.SWSlot").SWSlot
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    results = {"import GUI [ms]": (time.perf_counter() - t0) * 1e3}

    errors = []  # Exceptions raised in the Qt slots (printed by PySide6)
    sys.excepthook = lambda kind, error, trace: errors.append(
        f"{kind.__name__}: {str(error).splitlines()[0][:120]}"
    )
    messages = []  # Error dialogs of the GUI (log_error, QMessageBox)
    patch_box = mock.patch(
        "PySide6.QtWidgets.QMessageBox.critical",
        side_effect=lambda *args, **kwargs: messages.append(str(args[-1])[:120]),
    )
    patch_box.start()

    t0 = time.perf_counter()
    material_dict = load_module.load_matlib(matlib_path=join(DATA_DIR, "Material"))
    widget = DMachineSetup(material_dict=material_dict, machine_path=DATA_DIR)
    results["open DMachineSetup [ms]"] = (time.perf_counter() - t0) * 1e3

    path = join(DATA_DIR, "Machine", "Toyota_Prius.json")
    t0 = time.perf_counter()
    with mock.patch(
        "PySide6.QtWidgets.QFileDialog.getOpenFileName",
        return_value=(path, "Json (*.json)"),
    ):
        widget.b_load.clicked.emit()
    results["load machine [ms]"] = (time.perf_counter() - t0) * 1e3

    pages = {}
    t0 = time.perf_counter()
    for index in range(widget.nav_step.count()):
        start = time.perf_counter()
        widget.nav_step.setCurrentRow(index)
        app.processEvents()
        pages[widget.nav_step.item(index).text().strip()] = (
            time.perf_counter() - start
        ) * 1e3
    results[f"visit {len(pages)} pages [ms]"] = (time.perf_counter() - t0) * 1e3
    results["slowest page"] = max(pages, key=pages.get)
    results["slowest page [ms]"] = max(pages.values())

    def go_to(page_class, is_stator=True):
        for index in range(widget.nav_step.count()):
            text = widget.nav_step.item(index).text()
            if "Rotor" in text and is_stator:
                continue
            widget.nav_step.setCurrentRow(index)
            if isinstance(widget.w_step, page_class):
                return widget.w_step
        raise LookupError(page_class.__name__)

    def edit(line_edit, value):
        line_edit.clear()
        QTest.keyClicks(line_edit, str(value))
        line_edit.editingFinished.emit()

    machine = widget.machine
    page = go_to(SMachineDimension)
    t0 = time.perf_counter()
    edit(page.lf_SRint, 80.5)  # mm
    results["edit stator Rint [ms]"] = (time.perf_counter() - t0) * 1e3
    results["stator Rint"] = machine.stator.Rint

    page = go_to(SWSlot)
    slot_page = page.w_slot
    t0 = time.perf_counter()
    edit(slot_page.lf_H0, 1.1)  # mm
    results["edit slot H0 [ms]"] = (time.perf_counter() - t0) * 1e3
    results["slot H0"] = machine.stator.slot.H0
    count = len(errors) + len(messages)
    edit(slot_page.lf_H0, -1)  # Typed: the validator of the field drops the "-"
    results["H0 typed -1 mm -> slot H0"] = machine.stator.slot.H0
    slot_page.lf_H0.setText("-1")  # Not typed: clamped to the bottom by value()
    slot_page.lf_H0.editingFinished.emit()
    results["H0 text -1 mm -> slot H0"] = machine.stator.slot.H0
    results["H0 -1 mm, errors reported"] = len(errors) + len(messages) - count
    edit(slot_page.lf_H0, 1.1)
    try:  # The class check behind the GUI (not reached from the fields)
        machine.stator.slot.H0 = -0.001
        results["slot.H0 = -0.001 raises"] = "nothing"
    except Exception as error:
        results["slot.H0 = -0.001 raises"] = type(error).__name__
    results["slot H0 after the error"] = machine.stator.slot.H0

    with tempfile.TemporaryDirectory() as tmp:
        save_path = join(tmp, "Prius_GUI.json")
        t0 = time.perf_counter()
        with mock.patch(
            "PySide6.QtWidgets.QFileDialog.getSaveFileName",
            return_value=(save_path, "Json (*.json)"),
        ):
            widget.b_save.clicked.emit()
        results["save [ms]"] = (time.perf_counter() - t0) * 1e3
        saved = load_module.load(save_path)
        with open(save_path, encoding="utf-8") as file:
            content = json.load(file)
        content.pop("__save_date__", None)  # Date and version of the save
        content.pop("__version__", None)
        for label, text in (
            ("saved file (sha1)", json.dumps(content, sort_keys=True)),
            ("saved file, numbers as float (sha1)", json.dumps(_as_float(content), sort_keys=True)),
        ):
            results[label] = hashlib.sha1(text.encode()).hexdigest()[:10]
        results["saved file"] = content
    results["saved stator Rint"] = saved.stator.Rint
    results["saved slot H0"] = saved.stator.slot.H0
    patch_box.stop()
    results["errors"] = errors + messages
    widget.close()
    return results


def _as_float(value):
    """JSON content with the integers as floats (pydantic saves the integers
    given to a float field as floats, legacy and dataclass keep them)."""
    if isinstance(value, dict):
        return {key: _as_float(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_as_float(item) for item in value]
    if isinstance(value, int) and not isinstance(value, bool):
        return float(value)
    return value


def _print_differences(files, path=""):
    """Keys of the saved files whose values differ between the backends."""
    values = list(files.values())
    if all(isinstance(v, dict) for v in values):
        for key in sorted(set().union(*values)):
            _print_differences({n: v.get(key, "<missing>") for n, v in files.items()}, f"{path}.{key}")
    elif all(isinstance(v, list) for v in values) and len({len(v) for v in values}) == 1:
        for index in range(len(values[0])):
            _print_differences({n: v[index] for n, v in files.items()}, f"{path}[{index}]")
    elif any(v != values[0] for v in values):
        cells = ", ".join(f"{n}: {str(v)[:60]}" for n, v in files.items())
        print(f"- saved file differs at {path or '.'}: {cells}")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--gui":
        print(json.dumps(run_gui(sys.argv[2])))
        return
    if sys.argv[1:] == ["--gui"]:
        table = {}
        for name in BACKENDS:
            out = subprocess.run(
                [sys.executable, __file__, "--gui", name],
                capture_output=True,
                text=True,
            )
            lines = [line for line in out.stdout.splitlines() if line.startswith("{")]
            if out.returncode != 0 or not lines:
                print(f"{name} GUI failed:\n{out.stderr[-3000:]}", file=sys.stderr)
                continue
            table[name] = json.loads(lines[-1])
        names = list(table)
        print("| GUI scenario | " + " | ".join(names) + " |")
        print("|---|" + "---:|" * len(names))
        for row in next(iter(table.values())):
            if row in ("errors", "saved file"):
                continue
            values = [table[n].get(row, "") for n in names]
            cells = [f"{v:.3g}" if isinstance(v, float) else str(v) for v in values]
            print(f"| {row} | " + " | ".join(cells) + " |")
        for name in names:
            for error in table[name]["errors"]:
                print(f"- {name}: {error}")
        _print_differences({n: table[n]["saved file"] for n in names})
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--backend":
        print(json.dumps(run_backend(sys.argv[2])))
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--files":
        print(json.dumps(run_files(sys.argv[2])))
        return
    if len(sys.argv) == 3 and sys.argv[1] == "--methods":
        print(json.dumps(run_methods(sys.argv[2])))
        return
    if sys.argv[1:] == ["--methods"]:
        table = {}
        for name in BACKENDS:
            out = subprocess.run(
                [sys.executable, __file__, "--methods", name],
                capture_output=True,
                text=True,
            )
            lines = [line for line in out.stdout.splitlines() if line.startswith("{")]
            if out.returncode != 0 or not lines:
                print(f"{name} methods failed:\n{out.stderr[-3000:]}", file=sys.stderr)
                continue
            table[name] = json.loads(lines[-1])
        names = list(table)
        print("| Method / simulation [ms] | " + " | ".join(names) + " |")
        print("|---|" + "---:|" * len(names))
        for row in next(iter(table.values())):
            print(f"| {row} | " + " | ".join(f"{table[n].get(row, float('nan')):.3g}" for n in names) + " |")
        return
    files = {}
    for name in BACKENDS:
        out = subprocess.run(
            [sys.executable, __file__, "--files", name],
            capture_output=True,
            text=True,
        )
        lines = [line for line in out.stdout.splitlines() if line.startswith("{")]
        if out.returncode != 0 or not lines:
            print(f"{name} files failed: {out.stderr[-2000:]}", file=sys.stderr)
            continue
        files[name] = json.loads(lines[-1])
    table = {}
    for name in BACKENDS:
        out = subprocess.run(
            [sys.executable, __file__, "--backend", name],
            capture_output=True,
            text=True,
        )
        lines = [line for line in out.stdout.splitlines() if line.startswith("{")]
        if out.returncode != 0 or not lines:
            print(f"{name} failed:\n{out.stderr[-2000:]}", file=sys.stderr)
            continue
        table[name] = json.loads(lines[-1])
    names = list(table)
    rows = list(next(iter(table.values())))
    print("| Scenario [us] | " + " | ".join(names) + " |")
    print("|---|" + "---:|" * len(names))
    for row in rows:
        print(f"| {row} | " + " | ".join(f"{table[n].get(row, float('nan')):.1f}" for n in names) + " |")
    if files:
        names = list(files)
        print()
        print("| Machine files | " + " | ".join(names) + " |")
        print("|---|" + "---:|" * len(names))
        for row in [key for key in next(iter(files.values())) if key != "failed"]:
            print(f"| {row} | " + " | ".join(f"{files[n][row]:.1f}" for n in names) + " |")
        for name in names:
            for failure in files[name]["failed"]:
                print(f"- {name}: {failure}")


if __name__ == "__main__":
    main()
