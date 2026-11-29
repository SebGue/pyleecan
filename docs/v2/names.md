# Names of the v2 files

Proposal to review. Nothing is renamed yet: the switch (Step 4 of
[phase2_release.md](phase2_release.md)) applies the table once.

- Full table, one row per file (v1 path, path on the branch, v2 path, action):
  [tools/migration/name_map.csv](../../tools/migration/name_map.csv), to open in a
  spreadsheet.
- It is written by
  [tools/migration/build_name_map.py](../../tools/migration/build_name_map.py):
  **to change a name, change the rules at the top of this script** and run it
  again, the table is not edited by hand. The script refuses a file not placed,
  two files with the same name (capitals ignored) and a capital in a folder or a
  module name.

## Rules

1. Lowercase snake_case; acronyms kept together; no `_` before a number:
   `PWSlot10` -> `pw_slot10`, `LamSlotWind` -> `lam_slot_wind`.
2. A class name inside a name follows the module of the class:
   `test_SlotW11_meth.py` -> `test_slot_w11_meth.py`.
3. Kept as they are: class names, machine and material files
   (`Toyota_Prius.json`), test data files, images (the Qt resources use their
   names), `README`, `LICENSE`, `CHANGELOG`...

## Where things go

| Today | v2 | Example |
|---|---|---|
| `Classes_pydantic/<package>/` and `Methods_new/` | `pyleecan/<package>/` | `slot/slot_w11.py` with its methods |
| `Classes_pydantic/_*.py`, `classes_common/` | `pyleecan/_core/` | `_core/pyleecan_model.py`, `_core/class_lookup.py` |
| `load`, `save`, `Load/`, `Save/` | `pyleecan/_core/io/` | `_core/io/load_json.py` |
| `FEMM`, `GMSH`, `Plot/Pyvista` | `pyleecan/interfaces/` | `interfaces/femm/femm_pyleecan.py` |
| `Converter/MotorCAD` | `pyleecan/converter/utils/motorcad/` | `slotw11_h1.py` |
| `SciDataTool` functions | `pyleecan/scidatatool/utils/` | `conversions.py`, `plot/plot_2d.py` |
| shared functions | `pyleecan/utils/` | `labels.py`, `geometry.py`, `plot.py` |
| `GUI_pydantic` | `pyleecan/gui/` | `gui/dialog/d_machine_setup/sw_slot/pw_slot10/pw_slot10.py` |
| `Data` | `pyleecan/data/` | `data/machine/Toyota_Prius.json` |
| `Tests/New/Methods/Slot` | `tests/slot/` | `tests/slot/test_slot_w11_meth.py` |
| `Tests/New/Classes`, part of `Functions` | `tests/core/` | `tests/core/test_save_load.py` |
| `Tests/New/Plot`, `Validation`, `GUI` | `tests/plot/`, `tests/validation/`, `tests/gui/` | |
| `Tests/Data` | `tests/data/` | |
| `Doc`, `Tutorials`, `Exe_gen` | `docs/`, `tutorials/`, `tools/exe/` | `tutorials/01_tuto_machine.ipynb` |

## Deleted

| What | Why |
|---|---|
| v1 `Classes`, the `ClassesRef` CSV files, the v1 generators | replaced by the class modules |
| deprecated functions and aliases of `Functions_pydantic` | no fallback in v2 |
| `.pkl` and `.h5` saving (`load_hdf5` goes to `tools/migration`) | one file format |
| `parents.py`, `parent_types.py`, `parent_containers.py` | no parent links |
| GUI dialog `DClassGenerator` | edits the CSV class definitions, used by the v1 generators only |
| `Tests/New/Cross`, the tests of the generators | compare with legacy, test the generators |
| the legacy tests without counterpart, `find.py`, `excel_report_post_process.py` | |
| `pytest.ini`, `.pylintrc`, `MANIFEST.in` | `pyproject.toml` |

## To decide

1. **GUI prefixes.** The pages keep their letters (D dialog, S step, P page, W
   widget): `SWSlot` -> `sw_slot`, `PMSlot10` -> `pm_slot10`, `DMachineSetup` ->
   `d_machine_setup`. The rule keeps two capitals together, so `SWSlot` (step,
   winding slot) is `sw_slot` but `SWinding` is `s_winding`. Alternative: full
   words (`step_slot`, `page_slot_w10`), clearer but a much larger change.
2. **`PHoleMUD`** -> `p_hole_ud`, as its class `HoleUD` (the rule gives
   `p_hole_mud`).
3. **MotorCAD rules** keep their names (`slotw11_h1`, `embedded_breadloaf_holem63`):
   they are the names of the rules. Alternative: `slot_w11_h1`.
4. **`end_winding_lenght`**, `test_notche_addition`: spelling mistakes of v1,
   kept. To correct with the rename?
5. **`utils/plot.py`** (colors, hatches and text boxes of
   `Functions_pydantic/Plot/__init__.py`): name.
6. **Tests of the plots** kept apart (`tests/plot/`), or with their package
   (`tests/slot/`).
7. **Tutorials**: `tuto1_Create`, `tuto_4_Omp`, `tuto_Skew`... keep their unnumbered
   names in lowercase; the numbered series goes from 01 to 09.
8. **Generators** (16 modules, `review` in the table): the passes useful to
   convert the classes of the contributors go to `tools/migration/`, the others
   are deleted (to sort when the tool is written).
