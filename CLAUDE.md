# CLAUDE.md

Guide to the pyleecan code base for Claude Code. Keep it up to date while the
migration goes on (see "Keeping this file up to date" at the end).

## Project

Pyleecan (Python Library for Electrical Engineering Computational Analysis):
electrical machine design and simulation (machines, slots, windings, magnetics
with FEMM, forces, losses, structural, optimization, GUI in PySide6).

- Python 3.11 to 3.14 (tests: `uvx --with tox-uv tox -e 3.11`), managed with `uv` (`uv.lock`), build backend `uv_build`.
- Source in `src/pyleecan/`, tests in `Tests/`, tutorials in `Tutorials/`.
- Branch `switch_to_dataclass`: migration of the classes from the legacy
  CSV-generated classes to dataclass and pydantic classes.
  Overview (text of the v2 pull request): [docs/v2/roadmap.md](docs/v2/roadmap.md).
  Phase 1 steps (done, closed file: do not edit):
  [docs/v2/phase1_benchmark.md](docs/v2/phase1_benchmark.md);
  Phase 2 steps: [docs/v2/phase2_release.md](docs/v2/phase2_release.md).
  Detailed tasks (review lists, findings): [docs/v2/backlog.md](docs/v2/backlog.md).
  History: [CHANGELOG.md](CHANGELOG.md). "PLAN.md Step N" in a comment is
  Step N of `phase1_benchmark.md`, "BACKLOG.md" is `docs/v2/backlog.md`.
- Branch `release_v2` (from `switch_to_dataclass`, 2026-11-28): Phase 2.
  Pydantic is the only backend: the dataclass backend (`Classes_new`,
  `Functions_new`, `GUI_new`, `--backend`) was deleted on 2026-11-29
  (increments A-E of the backlog).
  The pydantic classes have no parent links: the methods get their
  containers as arguments (`slot.comp_height(lam=lam)`,
  `lam.get_label(machine=machine)`, `eec.comp_parameters(machine=machine)`);
  without them `container_or_parent` / `ancestor_with` return None, and a
  lamination label has no index (`Stator` instead of `Stator-0`).
- **Frozen since Step 12 (2026-11-22)**: `Methods_new` (every sub-package,
  `FROZEN_PACKAGES`) is edited by hand (Steps 13–17). The class generator
  builds `Classes_pydantic` from `Methods_new`, read through the shim
  `to_legacy_names`: keep the import forms it translates (imports of
  `Classes_pydantic` / `Functions_pydantic`, class loads as local imports).
  `Classes_new` / `Functions_new` in the generators are internal module names of
  the pipeline (no such package), replaced by its last pass.
  The class generator hoists the other method-level imports to the class
  module, except below a comment naming the reason ("circular",
  "ImportError" or "lazy import": a heavy optional dependency such as the
  swat_em plots, which load PySide6).
  After editing `Methods_new`, regenerate the classes.
- **`Tests/New` hand-maintained since Step 16 (2026-11-22)**: a change of a
  legacy test is ported by hand. The tests pass the containers of the methods
  (`slot.comp_height(lam=lam)`) and import the real packages
  (`pyleecan.Classes_pydantic...`).
- **`Functions_pydantic` and `GUI_pydantic` (except its `Gen_*` modules)
  frozen since 2026-11-29** (hand-written, Phase 2 increments B and C).
- The legacy folders change only through merges of upstream pull requests
  (Step 7). Since the freeze, a change merged in the legacy `Methods`,
  `Functions` or `GUI` is ported by hand.

## Package layout (`src/pyleecan/`)

| Folder | Role | Edit? |
|---|---|---|
| `Classes/` | Legacy classes, generated from the CSV files in `Generator/ClassesRef/` | Never |
| `Methods/` | Legacy methods, inlined into the legacy classes | Never |
| `Functions/` | Legacy functions | Never |
| `Classes_pydantic/` | Pydantic v2 classes, generated | Never by hand: change the generator |
| `Methods_new/` | Methods of the classes, written by the method generator from `Methods/` until the freeze | Hand-written since Step 12 (all sub-packages frozen); regenerate the classes after an edit |
| `Functions_pydantic/` | Functions of the pydantic classes | Hand-written since Phase 2 (`FUNCTIONS_FROZEN`) |
| `_vendor/` | Vendored smoot and swat_em (see its `VENDORED.md`) | Hand-maintained, as little as possible |
| `classes_common/` | Support of the classes: class lookup, `ClassInfo`, errors, checks, legacy dump/values, equality, custom setters, parent types | Hand-written (incl. `logger_context.py`: loggers without parents; `parents.py`: `container_or_parent` / `ancestor_with`, the only parent reads left since Steps 16-17, removed with the legacy layer; `legacy_values.load_folder`: folder of the file being loaded), except `errors.py` and `parent_types.py` (generated) |
| `Generator/` | Legacy generators (`ClassGenerator/*.py`, GUI, UML) and the CSV class definitions (`ClassesRef/`) | Legacy generator: never |
| `Generator/ClassGenerator/New/` | New generators (classes, methods, functions, tests) | Yes: this is where changes go |
| `GUI/`, `Data/`, `Results/` | Legacy GUI, reference machines/materials, outputs | GUI: never (legacy) |
| `GUI_pydantic/` | GUI on the pydantic classes; `Resources/pyleecan_rc.py` is a shim loading the legacy compiled resources | Hand-written since Phase 2, except the `Gen_*` modules (generated from `ClassInfo`) |

### Names of the v2 files

`tools/migration/name_map.csv` (written by `build_name_map.py`, rules at its top)
gives the v1 path, the path on the branch and the v2 path of every file; run the
script after adding or removing a file (`Tests/New/test_name_map.py`).
`pyleecan_migration/migration_map.json` (`build_migration_map.py`) gives the v2 target of every v1
import and the changed parameters; rebuild it after a change of signature
(`Tests/New/test_migration_map.py`). `pyleecan_migration/` is the tool of the users
(`convert.py`, `classes.py` for the CSV classes, `GUIDE.md`;
`Tests/New/test_migration_tool.py`, `test_migration_classes*.py`).
`switch_tree.py` (v2 tree from the last commit) and `switch_history.py` (its commits, on
a new branch) do the switch (`Tests/New/test_switch_scripts.py`): a change depending
on the layout (path, module name in a string) needs an entry in `EDITS`; `CLAUDE_v2.md`
replaces this file at the switch.

### New classes

- Sub-packages are snake_case, from the legacy packages: `converter`, `elmer`,
  `geometry`, `gui_option` (legacy `GUI_Option`), `import_data` (legacy
  `Import`), `loss`, `machine`, `material`, `mesh`, `optimization`, `output`,
  `post`, `scidatatool`, `slot`, `simulation`, plus `electrical`, `magnetics`,
  `force`, `structural` taken out of `Simulation`. Same tree in
  `Classes_pydantic/` and `Methods_new/`.
- Module names are snake_case, without `_` before a number
  (`geometry/arc1.py`, `slot/slot_w11.py`), and unique across
  sub-packages. Sub-package `__init__.py` files (generated) give their classes
  lazily (`from pyleecan.Classes_pydantic.slot import SlotW11`,
  `classes_common/lazy_classes.py`), without importing them.
- `_package` keeps the legacy package name during Phase 1.
- Bases: target `PyleecanModel` (`Classes_pydantic/_pyleecan_model.py`), and the
  legacy layer `LegacyModel` (`_legacy_model.py`) that the generated root classes
  inherit until it is removed (Phase 2 Step 5). Legacy-only behaviours (None
  everywhere, `-1` default, `as_dict`/`from_dict`/`copy`/`compare`, unknown
  keys ignored on load) live only in the legacy layer.
- Target API: `model_dump`, `model_validate`, `model_copy`, ndarray-aware `==`. No
  parent links in the target model.
- `ClassInfo` (`_class_info.py`) is built from the classes, not from CSV/JSON.
- The vendored code (smoot, swat_em) is in `pyleecan/_vendor` (hand-maintained,
  self-contained, `VENDORED.md`); the legacy copies
  (`Classes/_smoot`, ...) stay until the switch.
- Method errors are generated once in `classes_common/errors.py`; classes keep
  an alias attribute (`Segment.PointSegmentError`).

## Generators (`Generator/ClassGenerator/New/`)

| Module | Role |
|---|---|
| `run_generate_classes.py` | Entry point: classes, shared errors, sub-package `__init__`, `Gen_*` modules of the GUI |
| `class_generator.py` | Class assembly (fields, inlining, imports, `BACKENDS`, `ROOT_BASES`, sub-packages) |
| `generate_methods_new.py` | Wrote `Methods_new` from legacy `Methods` (modernization pipeline); since the freeze only its `__init__.py` (every package in `FROZEN_PACKAGES`) |
| `modernize.py`, `source_names.py`, `function_module_names.py` | Shared modernization passes and name mappings for methods and functions |
| `type_hints.py` | Type hints from the numpydoc docstrings |
| `legacy_fixes.py` | Fixes of legacy bugs, text replacements checked against the legacy source: methods (`LEGACY_FIXES`, applied to the `Methods_new` copies before modernization), GUI (`GUI_LEGACY_FIXES`), functions (`FUNCTION_LEGACY_FIXES`, applied by the functions generator when a legacy module is read, merges included) |
| `container_arguments.py`, `parent_reads.py` | Step 11: container arguments replacing the parent reads (`CONTAINER_ARGUMENTS`, fallback `classes_common.parents.container_or_parent`); classification report of the parent reads |
| `femm_object.py` | Interface objects gathering the functions of a folder: `femm_pyleecan` (`Functions/FEMM`, with the handler), `gmsh_pyleecan` (`Functions/GMSH`), `pv_plotter_pyleecan` (`Functions/Plot/Pyvista`) (static methods); aliases, callers |
| `moved_functions.py` | Legacy functions moved to a class as methods (`MOVED_FUNCTIONS`), deprecated aliases at the old paths; methods without legacy source (`NEW_METHODS`) and methods added by hand to the frozen `Methods_new` (`HAND_WRITTEN_METHODS`: a new module in a class folder is a method only once listed there, the method lists come from the CSV files) |
| `generate_function_new_classes.py` | Wrote the functions; frozen, kept for its tables (migration map) |
| `generate_gui_new.py` | Writes the `Gen_*` widget setup of `GUI_pydantic` (from `ClassInfo` and the `gen_list.json` files); conversion passes of the legacy GUI kept for the migration tool |

Full regeneration:

```
uv run python -m pyleecan.Generator.ClassGenerator.New.run_generate_classes
```

Rules: a moved pass must keep the generated classes byte-identical; passes are
idempotent; method sources hold no backend-specific logic.

Parallel run (`worker_pool.py`): one process pool for the whole run (the
work is pure-Python AST passes, threads would be serialized by the GIL). Task
functions must be module-level; the state of a step goes to the workers once
through a pickle file. A script that runs the generators must guard its code
with `if __name__ == "__main__":` (Windows workers re-import the main module).
Ruff is never called per class in a full run: the classes are built as drafts
(`generate_class(..., return_draft=True)`) and finished together
(`advance_class` / `run_ruff_requests`), one Ruff process per step.

Pitfalls:
- The generators delete and rewrite the generated folders: a shell whose
  working directory is inside one (e.g. `Methods_new/slot`) locks it on Windows
  (`PermissionError: [WinError 32]`) and the run stops halfway. Run from the
  repository root.
- `run_generate_classes(class_list=...)` takes CSV file names
  (`["ConvertMC.csv"]`), not class names.
- Type hints: `type_hints.py` drafts them from the numpydoc docstrings; the
  docstrings of the legacy `Methods` cannot be fixed, so incomplete ones are
  completed by `PARAMETER_OVERRIDES` / `RETURN_OVERRIDES`. Check a package
  with `uv run ty check src/pyleecan/Methods_new/<package>`.

## Tests

- `Tests/` holds the legacy suites; `Tests/New/` holds the tests of the pydantic
  classes (copied from the legacy tests, hand-maintained since Step 16), plus
  generator unit tests (`Tests/New/test_*.py`) and the comparison with the legacy
  classes (`Tests/New/Cross`, until the switch).
- Usual scope: `Tests/Classes` and `Tests/New/Classes`, plus the small tests
  of the generator feature being worked on. Do not run the long legacy-derived
  suites.

```
uv run pytest Tests/New/Classes
uv run pytest Tests/Classes
```

- Run the tests headless: `MPLBACKEND=Agg QT_QPA_PLATFORM=offscreen` (no figure
  or Qt window left open).
- Lint and types: `ruff`, `ty` (for example `uv run ty check src/pyleecan/Methods_new/slot`).

## Conventions

- One commit per increment; `[WiP]` prefix during the migration.
- Each new generator feature gets small unit tests.
- New packages and sub-packages are lowercase (PEP 8).
- Absolute imports (`ruff` TID252, `Tests/New/test_absolute_imports.py`), from the
  module of the class; relative ones only in `_vendor` and `Methods_new` (read by
  the generator, inlined at the switch).
- Keep the checkboxes of `docs/v2/phase2_release.md` and `docs/v2/backlog.md`
  and the CHANGELOG up to date: details and findings go in the backlog, the
  plan stays a short checklist. `roadmap.md` changes with the main decisions
  and the status of the steps.

## Keeping this file up to date

Update this file when the structure changes: a new package or generator
module, a step of the plan that changes where code lives (for example a frozen
`Methods_new` package, the Phase 2 layout), a new test command or option.
Keep it a map of the code base; the detailed plan stays in `docs/v2/`.
