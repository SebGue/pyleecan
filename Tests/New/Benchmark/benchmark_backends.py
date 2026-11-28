"""Backend comparison (PLAN.md Step 18): micro benchmarks of the class
implementations on the same scenarios.

Not a test module (not collected by pytest). Run from the repository root:

    MPLBACKEND=Agg uv run python -m Tests.New.Benchmark.benchmark_backends

Each backend is timed in its own subprocess (no shared import cache):
``legacy`` (the CSV-generated classes, reference), ``dataclass``
(``Classes_new`` + dacite) and ``pydantic`` (``Classes_pydantic``). The
result is a Markdown table on stdout (median of the repeats, in
microseconds per call unless stated).

    ... benchmark_backends --methods

times the method calls of two machines and electrical simulations without
FEMM instead (milliseconds per call).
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
    results["comp_surface (stator slot)"] = _time(
        lambda: prius.stator.slot.comp_surface(), 200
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
    tracemalloc.start()
    t0 = time.perf_counter()
    machines = {}
    failed = []
    for file_name in files:
        try:
            machines[file_name] = load(join(folder, file_name))
        except Exception as error:  # Reported, not timed again
            failed.append(f"{file_name}: {type(error).__name__}")
    load_time = (time.perf_counter() - t0) * 1e3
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


def main():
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
                [sys.executable, "-m", "Tests.New.Benchmark.benchmark_backends", "--methods", name],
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
            [sys.executable, "-m", "Tests.New.Benchmark.benchmark_backends", "--files", name],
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
            [sys.executable, "-m", "Tests.New.Benchmark.benchmark_backends", "--backend", name],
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
