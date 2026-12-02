# Names of the v2 files

Names decided on 2026-11-29, applied by the switch on 2026-11-30 (Step 4 of
[phase2_release.md](phase2_release.md)). Moved on 2026-12-01: `elmer` and `converter` (now
`interfaces/elmer`, `interfaces/motorcad`), `utils/labels.py` (`machine/utils`),
`utils/geometry.py` (`geometry/utils/plane_geometry.py`), `gui_option` (`gui/tools/units.py`).

- Full table, one row per file (v1 path, path on the branch, v2 path, action):
  [tools/migration/name_map.csv](../../tools/migration/name_map.csv), to open in a
  spreadsheet.
- It was written by `build_name_map.py` (deleted at the switch, see the tag
  `v2-before-switch`): the table is fixed data.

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
| shared functions | `utils/` of the lowest package using them, `_core/` | `machine/utils/labels.py` |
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

## Decisions (2026-11-29)

1. GUI names by the rule (`SWSlot` -> `sw_slot`, `SWinding` -> `s_winding`).
2. `PHoleMUD` -> `p_hole_ud`, as its class `HoleUD`.
3. The MotorCAD rules keep their names (`slotw11_h1`).
4. Spelling mistakes of v1 corrected with the rename: `end_winding_lenght` ->
   `end_winding_length`, `test_notche_addition` -> `test_notch_addition`.
5. `utils/plot.py` for the shared colors, hatches and text boxes.
6. Plot tests kept together in `tests/plot/` (2026-12-02: spread in the folders of their packages, Step 12).
7. Tutorials in lowercase, not renumbered.
8. GUI dialog `DClassGenerator` deleted.
9. Public imports of the support code (`_core` is private): `from pyleecan import
   load`, `from pyleecan.errors import SlotCheckError`.

## To decide

1. **Generators** (16 modules): deleted at the switch (decided 2026-11-29): the
   migration tool converts the user classes without them, and nothing is generated
   any more. The `gen_*.py` modules of the GUI are replaced by the fields of the
   classes (Step 6, 2026-11-30); `tools/gui/compile_ui.py` compiles the `.ui` and `.qrc` files.
