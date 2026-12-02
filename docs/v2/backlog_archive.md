# Backlog of the class refactoring (archive)

Frozen on 2026-12-02: the tasks done and their findings until then. The tasks left are in
[backlog.md](backlog.md).

Detailed tasks of the remaining steps of [phase1_benchmark.md](phase1_benchmark.md) and
[phase2_release.md](phase2_release.md), with the findings
and the reference data they need. A task done is checked here and summarized
in the [CHANGELOG](../../CHANGELOG.md); the step checkbox of the plan is checked
when all its tasks are done.

Modes: **generator** tasks change `Generator/ClassGenerator/New/` (never the
generated folders); **frozen** tasks edit `Methods_new` / `Functions_new` by
hand, after the freeze (Step 12).

## Step 5: legacy bugs

Found by `ty` on the first type hint pass. These lines raise an exception
when they run; they are fixed in the method generator (`legacy_fixes.py`,
`LEGACY_FIXES`: text replacements in the copies of the legacy modules, before
the modernization; a fix whose legacy text is not found stops the
generation), each listed under "Fixed" in the CHANGELOG. Fixes change the
behaviour against legacy only where legacy raised an error.

- [x] `VectorField.get_harm_xyz_along`: `pol2cart` not imported (NameError).
- [x] `EEC_SCIM._comp_flux_mean`: `n2abc(..., n=...)`, `n2abc` has no `n`
      parameter (TypeError); `n` is taken from the shape, argument removed.
- [x] `DataND.compare_along` / `compare_magnitude_along` /
      `compare_phase_along`: `get_interpolation` called without its `index`
      argument (TypeError). The index counts the axes left in each array
      (`get_along` squeezes the single-value axes, they are not interpolated).
      Extension axes (`"max"`, `"rms"`...) are still not handled (legacy limit).
- [x] `ModelBH.fit_model`: the last `else` branch calls `self.BH_func(H, Bs, a)`
      with undefined `Bs` and `a` (NameError), and `new_BH` is unbound there:
      smoothing with the fitted parameters. Also found: `Hmax` imposed without
      `Bmax` left `iteration` unbound; same 1% step as the `Bmax` extrapolation.
- [x] `ConvertMC.convert_slot_to_other` / `convert_slot_rotor_to_other`: the
      `else` branch builds its error message with `name_slot` before it is
      assigned (UnboundLocalError instead of NotImplementedError): the message
      gives the slot class.
- [x] `BoreSinePole.get_bore_line`: `raise ()` (TODO in the legacy code: a
      TypeError): `ValueError` with the number of intersections.
- [x] Checked (bug or `ty` limit):
  - `ElecLUTdq.run`: bug, `OutLoss` has no `Pjoule`... fields (TypeError when
    the LUT has loss models; still the case on `loss_fea`, #751). The losses
    go to `OutLoss.loss_dict`, one `OutLossModel` (`scalar_value`) per loss,
    named as in `LUTdq.interp_Ploss_dqh` (`joule`, `stator core`, `magnets`,
    `rotor core`, `proximity`). Reviewed with #751 (Step 7): the fix still
    applies; the loss names differ from `LossFEA.run` (open point of the
    #751 merge).
  - `OP.get_OP_array`: bug, `append` on the `*arg_list` tuple without
    arguments (AttributeError): converted to a list as in `OPMatrix`. Both
    `OP` and `OPMatrix` also sized `OP_matrix` before adding the default
    columns (IndexError): sized after.
  - `NotchEvenDist.get_notch_desc_list`: `ty` limit (value type of a dict
    mixing angles and objects).

## Step 6: class-specific functions

Rules: a legacy function moves into a class when it depends on that class's
meaning or data, not merely because a single class calls it today. A function
taking the object as first argument becomes a regular or private method;
`@staticmethod` only for functions that do not use the object. Heavy optional
dependencies (FEMM, gmsh, pyvista) stay imported inside the method. The old
path stays as a deprecated alias until Phase 2. SciDataTool internals are out
of scope.

Decision (2026-11-17, 17 modules used by a single class): moved `get_area`,
`get_indices_limited` (`MeshSolution`), `run_multisim_step` (`VarSimu`,
static). Kept as utilities: generic helpers (`circle_from_3_points`,
`comp_surface_num`, `cut_lines_between_angles`, `make_ndarray_equal`), FEMM
helpers working on the FEMM handler, not on `MagFEMM` (`comp_FEMM_torque`,
`comp_FEMM_Phi_wind`, `get_FEMM_BC_propname`), generic MeshSolution builders
(`build_meshsolution`, `build_solution_data`, `build_solution_vector`),
pyvista helpers (`plot_glyph_pv`, `plot_surf_deflection`), `get_path_binary`
(environment); `check_parent` goes with the parent links (Step 16). These
decisions may be revised by the per-module plan of Step 8.

## Step 7: integrate the open legacy pull requests

The legacy folders (`Classes`, `Methods`, `Functions`, the CSV files) are
never edited on this branch; they change only through these merges. The
generators then carry the changes to the new code.

- [x] #751 (branch `loss_fea`, last commit 694870ea4 "test_LossFEMM_Prius:
      update skew expected losses"): finished by the maintainer, except the
      time-domain core loss model (`comp_loss_time`, check commented in
      `test_LossFEMM_Prius`), left open.
- [x] #748: merge, regenerate, check (2026-11-21, with #749 and #752).
- [x] #749: merge, regenerate, check.
- [x] #751: merge, regenerate, check (2026-11-21, details below).
- [x] #752: merge, regenerate, check.

### #748, #749, #752 merge (2026-11-21)

The three pull requests are merged upstream (Eomys/pyleecan master
1e940df98, old layout). Through `loss_fea_src`: branch `upstream_old` =
`loss_fea` + upstream master (old layout, conflicts resolved there),
merged into `loss_fea_src`, then into `switch_to_dataclass`. `loss_fea`
itself is unchanged (it does not contain upstream master yet).

- #748 applies to `MagFEMM.get_FEMM_mesh_results` (`get_meshsolution`
  renamed by `loss_fea`); the `"\\mu"` labels of #752 kept with
  `mag.get_meshsolution()` in the FEMM meshsolution and parallelization
  tests.
- On this branch, the escapes of #752 were already fixed (raw strings,
  `/` in `path_tools`): kept; `setup.py` stays deleted.
- Regeneration: Segment, ForceTensor, MagElmer, MagFEMM, `load` and their
  tests only. The GUI change of #752 (`DMachineSetup`) has no new
  counterpart (GUI not migrated).

Checks: `Tests/Classes` 3937 passed; `Tests/New/Classes` 2855 passed and
`test_copy_out` failed with each backend; `Tests/New/Cross` 1405 passed;
`Tests/New/Methods` Geometry, Slot, Import, Simulation, Mesh: same failures
as before, plus `test_import_mesh_unv[unv_file0]` (below).
`ty`: geometry 21 -> 22, force 68, magnetics 159; force coverage 11/23,
5/10 (new `cross2d` helper of #752 not hinted).

- [x] Generator bug (pre-existing, fixed 2026-11-21 with the pyvista
      object): the pyvista import pass turns
      `from pyvista.plotting import Plotter` into `pv.plotting.Plotter` with
      `import pyvista as pv` only; pyvista 0.49 loads `pyvista.plotting`
      lazily (`AttributeError: module 'pyvista' has no attribute
      'plotting'`). The first plot of a process fails
      (`Functions_new/Plot/Pyvista/configure_plot.py`):
      `test_plot_contour_1group` before, `test_import_mesh_unv[unv_file0]`
      now that #752 fixed its file paths. Fix: also import the submodule
      (`import pyvista.plotting`) in `_apply_pyvista_import_style`.

### #751 merge (2026-11-21)

How the merge was done (to repeat for the next `loss_fea` commits):

- `loss_fea` still has the old layout (`pyleecan/`); a direct merge across
  the move to `src/pyleecan/` paired small CSV files wrongly (rename
  detection). The branch `loss_fea_src` holds `loss_fea` in the `src/`
  layout: merge of the move commit 1aa69709f with `-s ours` and the same
  `git mv pyleecan src/pyleecan`. `switch_to_dataclass` merges
  `loss_fea_src` (merge base: the move commit, no rename detection).
  Next `loss_fea` commits: merge `loss_fea` into `loss_fea_src` (pure
  rename, exact), then `loss_fea_src` into `switch_to_dataclass`.
- Six commits reverted on master before the move (Oct 30) are part of the
  pull request: `loss_fea` reverts three of them itself, and keeps the rotor
  mesh periodicity (3f077720b), `qs > 3` in `OutElec.get_electrical`
  (69db4c8e0) and the periodicity warning message (cc4c17888).
- Legacy side, resolved as the SciDataTool merge did: CSV types
  `SciDataTool.Classes.X.Y` written `Y`, `from SciDataTool import X`
  replaced by `Classes.X` imports (methods, functions,
  `Tests/Validation/Loss/test_loss_models.py`), CSV files normalized and
  legacy `Classes` regenerated by the legacy generator (black on `Classes`
  only); `requirements*.txt` removed (`ezdxf>=1.4.4` already in
  `pyproject.toml`); tutorials use `mag.get_meshsolution()`.
- Generator fixes found by the merge: a CSV description ending with `"`
  closed the attribute docstring (`LossFEA.type_loss_model_core`,
  `_attribute_docstring`); a legacy function module deleted upstream
  (`Functions/MeshSolution/build_meshsolution.py`) stayed in `Functions_new`
  and `Functions_pydantic` (`remove_stale_modules`; the hand-written modules
  of the freeze will have to be excluded, Step 12).

Checks: `Tests/Classes` 3937 passed; `Tests/New/Classes` 2855 passed and
`test_copy_out` failed with each backend (as before); `Tests/New/Cross` 1405
passed; `Tests/New/Methods/Simulation` and `Mesh`: same failures as before
the merge (`test_simu_get_OP_array`, `test_plot_contour_1group`, pydantic
`test_VarParamSweep_fct_save_load`); new `test_loss_models` 12 passed
(legacy and both backends); legacy `test_LossFEMM_Prius` passes.

Open points:

- [x] `test_LossFEMM_Prius` (`Tests/New`, dataclass): `KeyError: 'overall'`
      in `LossFEA.run`. The legacy code assigns `output.loss.loss_dict =
      loss_dict`, then adds `"overall"` to `output.loss.loss_dict` and reads
      it from the local `loss_dict`: it relies on the setter keeping the same
      dict, the new classes validate and store a copy. Fixed in `Methods_new`
      (`LossFEA.run` reads the stored dict back); checked 2026-11-22:
      passes with each backend.
- [ ] Loss names: `LossFEA.run` and `VarSimu.get_loss_datakeeper` use
      `"stator joule"`, `"rotor magnets"`, `"stator proximity"`;
      `LUTdq.interp_Ploss_dqh` and the `ElecLUTdq.run` fix use `"joule"`,
      `"magnets"`, `"proximity"`. To align on `loss_fea`.
- [ ] `ty` diagnostics of the packages touched (Step 14 table): loss 11 ->
      64, magnetics 144 -> 159, output 81 -> 83, simulation 62 -> 73. No new
      legacy bug (Step 5 kind); known causes: `Machine.rotor`,
      `Data.get_values` / `get_length`, `Solution.field` not declared on the
      bases, optional fields, DataKeeper functions given as strings (Step 13),
      two Returns sections listing 2 values for 3 returned
      (`LossModelJoule.comp_loss_freq`, `LossModelWindagePyrhonen.comp_loss_freq`).

For each merge:

- conflicts resolved in the generators, never in the generated folders;
- new CSV classes placed in their sub-package (moved physics classes:
  `class_generator`), new legacy functions handled by the functions
  generator, new tests by the test generator;
- `Tests/Classes`, `Tests/New/Classes` (both backends), `Tests/New/Cross` and
  the method tests of the packages touched pass;
- `HINTED_SUBPACKAGES` coverage and `ty` diagnostics of the packages touched
  updated in the Step 14 table; new legacy bugs added to Step 5.

## Step 8: refactor the remaining `Functions` modules

Goal: drastically reduce the utility functions left for Phase 2. Each module
of `Functions` (outside SciDataTool and the vendored code) gets a target:
moved to a class (`MOVED_FUNCTIONS`), merged with another module, kept as a
utility (`utils/` in Phase 2), or removed (dead code, deprecated first).

- [x] Inventory (2026-11-21, below).
- [x] Plan per module: decided with the maintainer, one group at a time
      (Decision column); each group done is listed in the CHANGELOG.
- [x] Generator support for the targets the Step 6 mechanism does not cover
      yet (e.g. merging modules, functions moved together as a group).
- [x] Apply the plan, one module or group per increment: deprecated aliases
      at the old paths, callers in `Methods_new` and `Functions_new` updated,
      test generator redirects, tests unchanged.
- [x] (2026-11-21) every module that stays a utility gets the hints
      (not the deprecated aliases, the vendored code, nor
      `Load/retrocompatibility.py`, split into `classes_common` by text):
      65 modules; `ty` on `Functions_new` 428 -> 582 diagnostics, mostly
      optional values used without check (`ax: Axes | None` in the
      SciDataTool plots) and wrong documented return types (Step 15).
      Tests as before.
- [x] Type hints drafted for the functions that stay utilities: run the
      `type_hints.py` pass in the functions generator (same rules as the
      methods), report the coverage and the `ty` diagnostics of
      `Functions_new`.

### Converter rule functions (2026-11-21)

The 24 `Converter/MotorCAD` modules are the functions of the complex
conversion rules: `other_to_P(self, ...)` / `P_to_other(self, ...)`, with
`self` the `RuleComplex` (it reads `unit_type`, `param_dict`, `get_other`,
`set_P`), loaded by name from `RuleComplex.fct_name`.

- [x] Static registry (decided): `Functions_new/Converter/rule_functions.py`,
      generated (`function_module_names.rule_functions_source`):
      `RULE_FUNCTIONS = {legacy rule name: module}` and
      `rule_function_module(fct_name)`; the `__import__` by name of
      `_set_fct_name` replaced (`redirect_rule_module_name`, local import),
      and `RuleComplex.convert_to_P` / `convert_to_other` read the registry
      when they run (`legacy_fixes`), so the unwired custom setter is no
      longer needed. Result: `Tests/New/Methods/Converter` 49 passed on
      both backends (43 failed before: `other_to_P` missing; the pydantic
      loader had a broken module name).
- [x] `slotW23_H1` deprecated (decided: no rule uses it,
      `add_rule_slotW23` converts H1 with a simple rule); not imported by
      the registry, loaded on request (`DEPRECATED_RULE_FUNCTIONS`, it
      warns).
- [ ] `path_tools.rel_file_path` never worked (found 2026-11-21): the
      relative `importName("..definitions")` always fails silently and
      `normpath` / `abspath` are not imported, so it returns the path
      unchanged (`DMatSetup` material paths stay absolute). Kept as is
      (parity); to fix with the maintainer (it changes the saved paths).
- [x] (2026-11-22, Step 15) Docstrings of the rule functions: `self` renamed
      `rule` (`rename_rule_self`, `function_module_names.py`, run by the
      functions generator on the `Converter/MotorCAD` modules; the
      `RuleComplex` calls them positionally), docstring `rule : RuleComplex`
      (they said `ConvertMC`), so the hint pass types it: 46/46 functions.
      `ty` on `Functions_new/Converter` 69 -> 71: the typed `rule` shows
      `other_unit_dict=None` given to `Rule.get_other` (`winding_layer`).
      Converter tests 49 passed with each backend. Test:
      `Tests/New/test_rename_rule_self.py`.

### Inventory

126 modules in `Functions` outside `SciDataTool`; 7 vendored (`_swat_em`,
`_smoot`, Phase 2 `_vendor/`) and 23 MotorCAD conversion rules (loaded by
name by `RuleComplex._set_fct_name`) are out of the per-module work: 96
modules to decide. Callers counted from the imports (AST) of the legacy
`Methods` (M), `Functions` (F), `GUI` (G), `Classes` (C) and `Tests` (T);
the classes are those of the calling methods. Already done in Step 6:
`MeshSolution.get_area`, `MeshSolution.get_indices_limited`,
`Simulation.VarSimu.run_multisim_step`; not copied: `copy`.

Targets: **class** (method of a class, `MOVED_FUNCTIONS`), **merge** (into
another module), **utility** (kept, `utils/` in Phase 2), **remove** (dead
code: deprecated alias in Phase 1, removed in Phase 2), **other step**.
Proposed targets are a starting point; the decision is the maintainer's.

| # | Group | Modules (callers) | Proposed target | Decision |
|---|---|---|---|---|
| 1 | Dead code | `Plot.plot_2D_Data`, `Plot.plot_3D_Data` (already deprecated), `Plot.animate_as_gif`, `Plot.Pyvista.get_arrows_plt`, `Geometry.create_surface`, `FEMM.comp_FEMM_Jcus`, `FEMM.create_FEMM_bar`, `Electrical.comp_MTPA`, `getattr_recursive`, `short_filepath`, `Converter.Utils.EquivalentError` (no caller) | remove | done (2026-11-21): deprecated (`DEPRECATED_MODULES`, the functions warn): `get_arrows_plt`, `create_surface`, `comp_FEMM_Jcus`, `create_FEMM_bar` (left out of `femm_pyleecan` / `pv_plotter_pyleecan`, at their legacy path), `getattr_recursive`, `short_filepath`; `plot_2D_Data`, `plot_3D_Data` deprecated before, `animate_as_gif` and `comp_MTPA` moved; `EquivalentError` (a class, shared error) removed in Phase 2 |
| 2 | Winding | `reverse_wind_mat`, `shift_wind_mat` (M6: Winding, WindingSC, WindingUD), `comp_cond_function` (M2: LamSlotWind, LamSlotMultiWind), `gen_phase_list` (M8 F2 T2), `find_wind_phase_color` (M3 F2) | class: `Winding` (wind matrix), `LamSlotWind` (conductor function); utility: phase list and colors | done (2026-11-21): `Winding`: static `reverse_wind_mat`, `reverse_layer`, `change_layer`, `permute_B_C`, `shift_wind_mat`, `find_wind_phase_color`, regular `get_phase_id` (connection matrix of the winding); `Conductor`: static `comp_cond_function`; `gen_phase_list` stays a utility |
| 3 | Optimization | `check_cstr`, `evaluate`, `tournamentDCD`, `update` (M2 each: OptiGenAlgNsga2Deap, OptiBayesAlgSmoot) | class: `OptiSolver` (shared base) or `OptiGenAlg` | done (2026-11-21): methods of `OptiGenAlgNsga2Deap` (`evaluate`, `check_cstr`; `tournamentDCD`, `update` static) |
| 4 | Simulation | `VarSimu.get_elec_datakeeper_dict` (M3), `VarSimu.log_datakeeper_step_result` (M1 F1) | class: `VarSimu` (as `run_multisim_step`) | done (2026-11-21): static methods of `VarSimu` |
| 5 | MeshSolution | `build_solution_data`, `build_solution_vector` (M3-4: MagFEMM, OutMag, OutLoss), `get_frame_meshsolution` (M12: loss models) | class: `SolutionData` / `SolutionVector` constructors (classmethods), `MeshSolution` method | done (2026-11-21): static `SolutionData.build_solution_data`, `SolutionVector.build_solution_vector`; `Output.get_frame_meshsolution` (it reads `output.mag`); deleted `build_meshsolution` kept as a deprecated alias of the `MeshSolution` constructor |
| 6 | Structural | `conversions` (M4: MeshSolution, Mode, SolutionVector; pol2cart, cart2pol...) | utility (math), merge with Geometry utilities | done (2026-11-21): deprecated, its functions in `SciDataTool.conversions` (below) |
| 7 | Geometry | `inter_line_circle` (M17), `inter_line_line` (M12), `inter_circle_circle` (M2), `circle_from_3_points` (M2), `comp_flower_arc` (M4), `cut_lines_between_angle` (M2), `comp_surface_num` (M1), `merge_notch_list` (M2 G1: Lamination), `transform_hole_surf` (M6: Hole, Lamination...) | utility (geometry); class: `Lamination.merge_notch_list`, `Hole` / `Lamination` for `transform_hole_surf` | done (2026-11-21): `inter_line_circle`, `inter_line_line` (with `find_line_eq`), `inter_circle_circle`, `circle_from_3_points`, `comp_flower_arc`, `cut_lines_between_angle`, `comp_surface_num` merged in `utils/geometry.py` (`MERGED_MODULES`, the legacy paths deprecated aliases, the callers redirected); static `Lamination.merge_notch_list`, static `Hole.transform_hole_surf` (the alias of `merge_notch_list` imports the shared `NotchError`) |
| 8 | Electrical | `dqh_transformation` (M8 F1 T2), `dqh_transformation_freq` (M2 F1 T1), `comp_loss_joule` (M2: LUTdq, LossModelWinding) | utility (dqh); class or merge for `comp_loss_joule` | done (2026-11-21): dqh (methods `DataTime.n2dqh`, `DataFreq.n2dqh`, `DataDual.n2dqh`, the other functions merged in `SciDataTool.dqh_transformation`, checks dropped); `comp_loss_joule` deprecated (not used); `comp_MTPA` method of `LUTdq` |
| 9 | Plot | `init_fig` (M32 G4), `get_color_legend_from_surface` (M7: laminations), `set_plot_gui_icon` (M1 G15), `Pyvista.configure_plot` (M5), `Pyvista.plot_mesh_field` (M2), `Pyvista.plot_glyph_pv` (M1), `Pyvista.plot_surf_deflection` (M1) | utility (plot); pyvista helpers merged in one module | done (2026-11-21): pyvista functions in `pv_plotter_pyleecan` (static methods); `animate_as_gif` to `Data`; `get_color_legend_from_surface` static method of `Machine` (the colors read from the configuration when called); `init_fig` to `utils`; `set_plot_gui_icon` to the GUI (`Tools`, imported by `LamSlotWind.plot_mmf_unit` when it plots) |
| 10 | FEMM | 18 used modules (draw, materials, circuits, boundary conditions, sliding band, mesh parameters; mostly F callers inside FEMM, M: MagFEMM, Surface, HoleM61) | utility package (`femm/`), with `MagFEMM` / `Surface` methods for `comp_FEMM_torque`, `comp_FEMM_Phi_wind`, `get_FEMM_BC_propname`, `get_mesh_param` | done (2026-11-21): object dedicated to the FEMM interface, `femm_pyleecan`, in a new sub-package `femm`, all the functions as its methods; the current handler (`_FEMMHandler`) becomes `femm_pyleecan.handler` |
| 11 | GMSH | 7 modules (`draw_GMSH` M2: MagElmer, StructElmer; `gen_3D_mesh` G1 T2; the others F) | utility package (`gmsh/`) | done (2026-11-21): `gmsh_pyleecan` gathers the gmsh functions as static methods (as close as possible to legacy, to be improved later) |
| 12 | Load / Save | `load` (M3 G7 C281 T113), `save` (C281), `load_switch` (generated), `Load.*` (6), `Save.*` (4) | utility package (`io/`), `load_switch` replaced by the class lookup | decided (2026-11-21): `retrocompatibility` to `classes_common` for now; Phase 2: one class to load (retrocompatibility included) and one class to save the pyleecan objects; closed as it is (decided 2026-11-21) |
| 13 | Root helpers | `labels` (M117 F20), `init_environment` (G2), `path_tools` (M4 G2), `make_ndarray_equal` (M1), `get_path_binary` (M3), `GUI.log_error` (M3 G16) | utility; `log_error` with the GUI (Step 10) | done (2026-11-21): `labels`, `path_tools`, `init_environment`, `make_ndarray_equal`, `get_path_binary` moved to the `utils` package (`MOVED_MODULES`: whole modules, the legacy paths deprecated modules re-exporting the names); `log_error` moved to the GUI (`GUI_new/Tools/log_error.py`, the mesh methods log their errors) |
| 14 | Other steps | `get_logger` (Step 9), `check_parent` (Step 16), `Load.import_class` (`classes_common.class_lookup`, Step 12 loaders), `Converter.Utils.ConvertionError` (shared errors, done) | other step | covered by the other steps (decided 2026-11-21) |

### Type hints of the Step 8 methods (2026-11-21)

- Moved methods (`Methods_new`): 94/94 parameters, 29/29 returns, with
  overrides for the docstrings missing types (`type_hints.py`); DEAP
  individuals typed `Any`; `callable` / `function` -> `Callable`.
- Interface objects and merged module (`Functions_new`): the type hint
  pass runs in the functions generator for `HINTED_FUNCTION_MODULES`
  (after the import rewriting), and covers the methods of the classes:
  `femm_pyleecan` 133/133 parameters, 23/23 returns; `gmsh_pyleecan`
  48/48, 11/11; `pv_plotter_pyleecan` 32/32, 5/5;
  `SciDataTool.dqh_transformation` 48/48, 15/15. The handler of
  `femm_pyleecan` comes from `classes_common.femm_handler` (it was the
  legacy class).
- `ty` with the hints: femm_pyleecan 97, gmsh_pyleecan 68,
  pv_plotter_pyleecan 5, dqh_transformation 5 diagnostics (known causes:
  `Machine.rotor`, optional fields, legacy 0/1 for bool, `init_dict`);
  Methods_new optimization 64, scidatatool 41, output 107.
- Legacy bugs found: `animate_as_gif` used an undefined `data` (NameError,
  fixed in `legacy_fixes.py`); [x] `comp_MTPA` (no caller; deprecated
  2026-11-22, Step 15) calls
  `EEC.comp_parameters` with arguments that no longer exist (`Trot`,
  `Id_array`, `Iq_array`) and `EEC.solve` with too many arguments: not
  updated to the current EEC API.

### PyVista object (2026-11-21)

- `pv_plotter_pyleecan` (`Functions_new/Plot/Pyvista/pv_plotter_pyleecan.py`),
  from the 5 modules of `Functions/Plot/Pyvista`: static methods first
  (decision), same generator as the FEMM and gmsh objects (dotted
  folders supported). Callers: the `MeshSolution` plots, `Output.plot_B_mesh`
  (`pv_plotter_pyleecan.configure_plot(...)`); legacy paths: deprecated
  aliases.
- `pv.plotting` bug fixed: the pyvista import pass imports the submodules
  loaded on demand by pyvista (`import pyvista.plotting`, `pyvista.core`)
  next to `import pyvista as pv` (`_import_pyvista_submodules`, unit test);
  `test_plot_contour_1group` and `test_import_mesh_unv` pass with each
  backend.
- Group 9 left: `init_fig`, `set_plot_gui_icon`, `get_color_legend_from_surface`
  (to `Machine`, after its config defaults), deprecated `plot_2D_Data` /
  `plot_3D_Data`, `animate_as_gif` (done).
- Checks: `Tests/New/Methods/Mesh` and `Import` 70 passed with each backend;
  class and cross tests as before.

### gmsh interface object (2026-11-21)

- `gmsh_pyleecan` (`Functions_new/GMSH/gmsh_pyleecan.py`), from the 7
  modules of `Functions/GMSH`: static methods only (decision: as close as
  possible to legacy, the object gathers the functions and is improved
  later; the gmsh API is a module, no handler). Same generator as
  `femm_pyleecan` (`femm_object.py`, `InterfaceObject` description:
  folder, class, handler or none).
- Callers: `MagElmer.comp_flux_airgap`, `StructElmer.gen_mesh` call
  `gmsh_pyleecan.draw_GMSH(...)`; the legacy GMSH paths are deprecated
  aliases.
- Checks: gmsh tests (`test_gmsh`, `test_gmsh2`) pass with each backend
  (through the aliases) and legacy; class and cross tests as before.

### FEMM interface object (2026-11-21)

- `femm_pyleecan`, plain helper class written by the functions generator
  (`femm_object.py`) from the 20 modules of `Functions/FEMM`, in
  `Functions_new/FEMM/femm_pyleecan.py` (and `Functions_pydantic`): a
  `femm` sub-package would be the same folder as `FEMM` on Windows, and
  `Classes_new` is rewritten at each run (Phase 2: `pyleecan/femm/`).
- One object per FEMM handler (per parallel worker): `self.handler` is
  the `_FEMMHandler`; `OutMagFEMM.handler_list` holds the objects. The
  functions taking `femm` are methods (`femm.mi_...` ->
  `self.handler.mi_...`, `femm` given to another function -> the
  object), the others static methods; `FEMMError` imported from the
  shared errors.
- Callers (`MagFEMM` methods, geometry `draw_FEMM`, `HoleM61`): calls
  `f(femm, ...)` -> `femm.f(...)`, `_FEMMHandler()` -> `femm_pyleecan()`,
  `femm.mi_...` -> `femm.handler.mi_...` in the functions with a `femm`
  variable; the import of `femm_pyleecan` stays in the function (circular
  import comment). Type hints: `femm : FEMMHandler` -> `femm_pyleecan`.
- The legacy FEMM paths are deprecated aliases (a handler or a
  `femm_pyleecan` object accepted). The GUI (legacy) still uses the
  legacy functions (Step 10).
- Checks: `test_LossFEMM_Prius` runs FEMM through `femm_pyleecan` with each
  backend, up to the known loss error (`KeyError: 'overall'`, #751 open
  point), as before; legacy passes; class, cross, geometry and slot tests
  as before; `ty` geometry 22, magnetics 159 (unchanged); unit tests
  `Tests/New/test_femm_object.py`.

### retrocompatibility (2026-11-21)

- `classes_common/retrocompatibility.py`, written by the functions
  generator from the adapted Functions_new module (relative imports from
  `classes_common`): the conversions building objects (`OPMatrix`,
  `OPdq`, `WindingUD`) get the class from the lookup of the backend,
  `convert_init_dict(init_dict, import_class)`, kept for the conversion
  in a context variable (the converters keep their signatures; an error
  names the missing lookup).
- `Functions_new` / `Functions_pydantic` `Load/retrocompatibility.py`:
  the shared functions re-exported, `convert_init_dict(init_dict)` bound
  to the `import_class` of the backend (`load` and the tests unchanged).
- Phase 2 (phase2_release.md): one class to load (retrocompatibility included) and
  one class to save the pyleecan objects.
- Checks: retrocompatibility tests as before with each backend (2
  failures before the change: parent type of `VarParamSweep`,
  `OptiConstraint._keeper_str`); class and cross tests as before; the
  `OPMatrix` conversion builds the class of each backend.

### comp_MTPA (2026-11-21)

- Method of `LUTdq` (no caller): the LUT is its second parameter
  (`MovedFunction.self_parameter`: moved first and renamed self; the
  alias keeps the legacy signature `comp_MTPA(machine, LUT, ...)`). Its
  class imports (`EEC_PMSM`, `Electrical`, `InputCurrent`, `OPdq`,
  `Simu1`) stay in the method (`local_imports`).
- Group 8 done: dqh, `comp_loss_joule` (deprecated), `comp_MTPA`.

### animate_as_gif (2026-11-21)

- Static method of `Data` (no caller). Its `VectorField` import goes in
  the method (`MovedFunction.local_imports`, comment marking the circular
  import: `VectorField` imports `DataND`, which imports `Data`).

### dqh transformations (2026-11-21)

- `n2dqh_DataTime` -> `DataTime.n2dqh`, `n2dqh_DataFreq` -> `DataFreq.n2dqh`,
  `dqh2n_DataTime` -> `DataTime.dqh2n`, `dqh2n_DataFreq` -> `DataFreq.dqh2n`
  (`MovedFunction.function`: legacy name of a renamed method); in a
  method, a function of the merged module with the name of the method is
  imported as `<name>_fct` (`n2dqh as n2dqh_fct`, `n2dqh_freq as
  n2dqh_fct`);
  `DataDual.n2dqh` and `DataDual.dqh2n` (new methods, `NEW_METHODS`) build
  the `DataTime` of its time data (`axes_dt`, `values_dt`) and call the
  `DataTime` method: the
  legacy checks switched the axes and values of the object to the time
  ones.
- The other functions of `Electrical.dqh_transformation` and
  `Electrical.dqh_transformation_freq` in one module,
  `Functions_new/SciDataTool/dqh_transformation.py` (`MERGED_MODULES`):
  the frequency versions renamed `n2dqh_freq`, `abc2dqh_freq`,
  `dqh2n_freq`, `dqh2abc_freq`, `get_phase_dir_freq` (same names as the
  time ones); `_check_data`, `_check_DataTime`, `_check_DataFreq` and
  their calls dropped (an `else` left empty is removed). The class
  imports of the merged module are in its functions (the classes import
  it for their methods: import cycle otherwise).
- The legacy paths are deprecated aliases (a renamed method is called on
  its class: `DataFreq.n2dqh(obj, ...)`, the legacy function accepted a
  `DataTime`); the callers of `Methods_new` / `Functions_new` call the
  methods or import from the merged module (`as` for the renamed
  functions).
- Behaviour change: a plain `DataND` (neither `DataTime`, `DataFreq` nor
  `DataDual`) has no `n2dqh` (the legacy checks accepted it); the callers
  of pyleecan pass `DataTime` / `DataFreq` objects.
- Checks: class tests, cross tests as before; dqh tests 10 passed with
  each backend (through the deprecated aliases); the three methods,
  `dqh2n_DataTime` and the aliases checked against legacy with a script;
  `Tests/New/Methods/Simulation` and `Machine` as before; `ty`:
  scidatatool 32 -> 27, electrical 143 -> 137.

### Deprecated modules (2026-11-21)

- `Plot.plot_2D_Data`, `Plot.plot_3D_Data` (no caller, replaced by the
  `Data` methods): `DEPRECATED_MODULES`, the functions generator adds a
  `DeprecationWarning` at the start of their public functions
  (`deprecate_source`, with a unit test).
- `Electrical.comp_loss_joule`: to `LamSlotWind` if used (decision); it
  is imported by `LUTdq.interp_Ploss_dqh` and `LossModelWinding.comp_loss`
  but never called: deprecated instead (the unused imports stay in the
  method modules, importing does not warn).
- [x] `Plot.get_color_legend_from_surface` to `Machine` (done
      2026-11-21: static method, local import in the lamination plots;
      the colors read when called, `legacy_fixes`; `Slot.plot_active`
      and the `SlotM10` / `SlotM11` schematics read `WEDGE_COLOR` /
      `KEY_COLOR` with the `"y"` default the import used to set). Left:
      the `Slot.KEY_COLOR` class constant (CSV) reads the configuration
      without default (as legacy: `KeyError` on a configuration without
      it). The legacy note: the
      module sets default colors in `config_dict` at import
      (`WEDGE_COLOR`, `KEY_COLOR`, read by `Slot.plot_active` and the
      `SlotM10` / `SlotM11` schematics) and the plots import its
      constants (`PHASE_COLORS`, `PLUS_HATCH`, `MINUS_HATCH`): the
      defaults and the constants to move first (with the pyvista /
      plot rework, group 9).
- [x] `GUI.log_error` (decided: in a GUI module, where it is used most;
      done 2026-11-21: `GUI_new/Tools/log_error.py`, the deprecated module
      at the legacy path, the 3 mesh methods `get_logger(self).error(...)`
      by `legacy_fixes`):
      16 GUI modules and 3 mesh export methods (`MeshVTK.save_vtk`,
      `MeshMat.save_vtk`, `MeshSolution.export_to_mat`) call it; moved
      with the GUI in Step 10 (`GUI_new`), the mesh methods logging
      through their logger (Step 9).
- [x] `Structural.conversions` deprecated (2026-11-21): merged into
      `SciDataTool.conversions` (`MERGED_MODULES`, the target being one of
      the merged legacy modules): `xyz_to_rphiz`, `xyz_to_rphiz_field`,
      `rphiz_to_xyz_field` give the same results as the SciDataTool ones
      (not duplicated); `cart2pol` / `pol2cart` (angle from the points)
      added as `cart2pol_points` / `pol2cart_points`, `rphiz_to_xyz` (z kept)
      as `rphiz_to_xyz_3d`; `DimError` from the shared errors. Callers
      (`MeshSolution.get_field`, `SolutionVector.get_field`, `Mode`) import
      the SciDataTool functions; checked against legacy with a script,
      `Tests/New/Methods/Mesh` 42 passed with each backend.

### Group 5 (2026-11-21)

- `get_frame_meshsolution(output, group, loss_name)` takes the output:
  regular method of `Output` (`output.get_frame_meshsolution(group, ...)`
  in the 12 loss models), not of `MeshSolution`.
- `build_meshsolution` (deleted by #751, it only called the `MeshSolution`
  constructor): deprecated alias written by the functions generator
  (`REMOVED_FUNCTION_ALIASES`, for the modules deleted from legacy).
- Checks: class tests and cross tests as before; `Tests/New/Methods/Mesh`
  and `test_loss_models` as before (`test_plot_contour_1group`: pyvista
  generator bug); constructors, `get_frame_meshsolution` and the alias
  checked against legacy with a script.

### Group 2 (2026-11-21)

- Decision: `comp_cond_function` (single conductor winding function) to
  `Conductor`; the other functions to `Winding`, including the other
  public functions of their modules (`reverse_layer`, `change_layer`,
  `permute_B_C` of `reverse_wind_mat.py`, `get_phase_id` of
  `find_wind_phase_color.py`, used by `MagElmer` and the FEMM
  functions); `gen_phase_list` stays a utility.
- Static or regular (decision 2026-11-21): `self.wind_mat` is the raw
  matrix; `get_connection_mat` applies the transformations to a copy.
  The five transformations stay static (steps on an intermediate matrix
  of `get_connection_mat` / `WindingUD.init_as_*`). `get_phase_id` is a
  regular method reading the connection matrix:
  `get_phase_id(self, Nrad, Ntan, Zs, wind_mat=None)`, default
  `self.get_connection_mat()`, legacy body in the static
  `_get_phase_id(wind_mat, ...)`; the callers holding `wind_mat =
  obj.get_connection_mat(...)` call `obj.get_phase_id(...,
  wind_mat=wind_mat)` (MagElmer, FEMM). `find_wind_phase_color` stays
  static: the plots call it without matrix on purpose (no winding,
  `WindingSC`, `get_connection_mat` error: first phase color); it calls
  `Winding._get_phase_id`. Regular method with the guard in the plots:
  Step 16.
- Generator support added (`moved_functions.py`): several moved functions
  in one legacy module (tuple in `MOVED_FUNCTIONS`: one method module
  each, one deprecated alias each, calls between them on the class); a
  static method called outside its class (`LamSlotWind.plot`,
  `comp_wind_function`, `MagElmer.solve_FEA`) goes through the class,
  imported in the calling function; the same redirection in the
  functions generator (`Functions_new` FEMM functions call the method,
  not the deprecated alias); bound functions (`MovedFunction.bound`:
  regular method with the parameter optional, static `_<method>`
  implementation, receiver taken from the nearest `x = obj.getter(...)`
  assignment of the caller). Class generator: a module constant of a
  static method is read on the class (`Winding.PHASE_COLORS`; it was
  read on the first argument); the imports of the module's own class in
  the functions and `if TYPE_CHECKING:` blocks are removed
  (`Winding`, `XOutput`, `DataFreq`, `DataND`, `VectorField`, `VarSimu`).
  Type hints: `find_wind_phase_color` takes `wind_mat` or None and
  returns `(color, sign)` (overrides; `ty` machine stays at 38).
- Checks: `Tests/Classes` 3937 passed; `Tests/New/Classes` 2855 passed and
  `test_copy_out` failed with each backend; `Tests/New/Cross` 1405 passed;
  `Tests/New/Methods/Machine` 77 passed, 2 failed as before
  (`test_get_polar_eq_SCIM`, `test_notch`: `Circle(xy=...)`); winding
  tests and plots (29 files): the same 23 failures as before the change;
  the 8 moved functions (and `get_phase_id` with its default) and the
  aliases checked against legacy with a script, on each backend.

### Groups 3 and 4 (2026-11-21)

- Optimization: only `OptiGenAlgNsga2Deap.solve` calls the four functions
  (`OptiBayesAlgSmoot.solve` imported them without using them, and has its
  own `evaluate(input_x)`): methods of `OptiGenAlgNsga2Deap`, not of
  `OptiSolver` (an `evaluate` on the base would be overridden with another
  signature). The functions work on the DEAP individuals of
  `create_toolbox`. `choseDCD` (helper of `tournamentDCD`) becomes a static
  method too.
- Simulation: `get_elec_datakeeper_dict` and `log_datakeeper_step_result`
  static methods of `VarSimu` (they do not use the object).
- Generator support added: a static method called from a daughter class
  (`VarLoadCurrent`, `VarLoadVoltage`: `self.get_elec_datakeeper_dict()`),
  or from a static method (`run_multisim_step`:
  `VarSimu.log_datakeeper_step_result`, class imported in the function);
  the helpers of a static method module are called on the class (class
  generator; `self.choseDCD` before, a NameError); the Python 2 branches of
  the `sys.version_info` tests are removed (`remove_python2_branches`, both
  pipelines: `evaluate` was kept as a broken import of the legacy path,
  the class generator does not inline a top-level `if`).
- Checks: `Tests/Classes` 3937 passed; `Tests/New/Classes` 2855 passed and
  `test_copy_out` failed with each backend; `Tests/New/Cross` 1405 passed;
  legacy `test_zdt3`, `test_Binh_and_Korn` pass. In `Tests/New`, these two
  and `test_post_var_simu` fail before reaching the moved methods, as
  before this change (custom setters: `OptiDesignVarInterval._setter_str`,
  DataKeeper functions given as strings, Step 13); `tournamentDCD`,
  `get_elec_datakeeper_dict` and the deprecated aliases checked against
  legacy with a script (same selection with a fixed seed).
- `ty`: optimization 65 -> 64, simulation 73 -> 84 (the moved functions
  are checked in `Methods_new` now: DataKeeper functions given as
  strings).
- Found on the way (#751, fixed): `LossModelBertotti.plot_fitting` and
  `LossModelSteinmetz.plot_fitting` imported the `comp_loss_val` helper of
  the `comp_coeff` method module (a module function decorated
  `@staticmethod` in legacy): runtime import of a method source in the
  classes (`test_no_runtime_import_of_method_sources` failed since the
  #751 merge). Class generator: a `@staticmethod` module function is a
  helper like an undecorated one, and a helper imported from another
  method module of the class is called on the class
  (`_remove_sibling_helper_imports`): `comp_loss_val` is a static method
  in the body of both classes, called by `comp_coeff` and `plot_fitting`
  as `self.comp_loss_val`.

## Step 9: logger chain

`get_logger` walks the parents to find a `logger_name`. Calls on 2026-11-17:
169 in 94 `Methods_new` modules, 6 in `Functions_new`
(`Functions_new/get_logger.py`, `PyleecanClass.get_logger`).

- [x] Inventory (2026-11-21): 16 classes have a `logger_name` field
      (Simulation, its models, the outputs, Machine, OptiSolver, Elmer,
      Loss); `Simulation.init_logger` sets per-simulation names
      (`<simulation>`, `<simulation>.Machine`, `.Magnetics`, ...) on the
      simulation, its models and the output, with the per-simulation log
      file handlers; 177 `get_logger()` calls in Methods_new / Functions_new.
- [x] Target (chosen 2026-11-21, maintainer away; to confirm): context
      logger, `classes_common/logger_context.py`. `get_logger(obj)`: the
      object's `logger_name`, else the simulation in progress
      (`logger_context(simulation)`, set by `Simulation.run` around its
      body, the name read when the logger is requested so after
      `init_logger`; nested simulations of a multi-simulation get their
      own context), else the parents (legacy layer, Phase 1), else the
      default logger. Difference with legacy: an object without
      `logger_name` in a simulation logs to the simulation logger instead of
      the logger of its nearest parent with one (`<simulation>` instead of
      `<simulation>.Machine`): same log file.
- [x] Generator pass (`modernize.redirect_get_logger`, methods and
      functions): `x.get_logger()` -> `get_logger(x)`, the imports of the
      legacy function redirected; `wrap_logger_context` for
      `LOGGER_CONTEXTS` (`Simulation.run`; the comments above the first
      statement stay in the block: import guard of `Output` / `XOutput`).
      Unit tests: `Tests/New/test_logger_context.py`.
- [x] `Functions.get_logger` deprecated (`DEPRECATED_MODULES`); the base
      `get_logger` methods (`PyleecanClass`, `PyleecanModel`) use
      `classes_common.logger_context`.
- [ ] Remove the parent fallback and the base method in Phase 2, with the
      parent links (decided 2026-11-21: the fallback stays in Phase 1).
- Checks: class and cross tests as before, Simulation and Machine method
  tests as before; `test_LossFEMM_Prius` (pydantic) writes the
  per-simulation log file with the simulation logger names.

## Step 10: GUI, first pass

Inventory of the legacy GUI (`src/pyleecan/GUI`, 2026-11-21):

| Item | Count |
|---|---|
| Python modules | 375, of which 92 Qt Designer modules (`Ui_*`) |
| Modules importing classes | 89 (104 distinct classes) |
| `Gen_*` widget classes (legacy GUI generator, from the CSV files) | 64 |
| `check()` calls (validation of the edited objects) | 74 in 55 modules |
| `except SlotCheckError` | 53 |
| Direct object parent reads (`hole.parent.parent`, `lam = self.hole.parent.copy()`) | 9 in 5 modules |
| Field assignments from widgets (`self.obj.X = ...`, `self.lam...`, `self.slot...`) | about 94 |
| `-1` conventions | 12 |
| `get_logger` calls | 14 |
| Legacy tests (`Tests/GUI`), generated copies (`Tests/New/GUI`) | 78, 78 |

Most of the parent dependency is indirect: the dialogs edit a slot, hole or
winding inside its lamination and call its methods (`check()`, `comp_*`),
which read the parents. Step 11 changes these signatures: the GUI must be
generated first so that the same passes rewrite its calls.

- [x] GUI generator (`generate_gui_new.py`, 2026-11-21, called by
      `run_generate_classes` after the functions): `GUI_new` from `GUI` with
      the method pipeline (FEMM object, moved functions, loggers, `Methods`
      imports, `modernize_names`: class and function imports, keyword
      constructors, shared errors), then `MODULE_REDIRECTS`
      (`Classes._ClassInfo`), the `Functions.x` left (`Functions.load`,
      `Functions.Load.import_class`) to `Functions_new.x`, and the GUI
      self-imports to `GUI_new` (`redirect_imports`, relative imports kept
      from the package root). `Ui_*` modules go through the same pipeline;
      `.ui` and `.json` files copied. `Resources` (28 MB) is not copied:
      `__init__.py` (`pixmap_dict`) copied, `pyleecan_rc.py` is a generated
      shim loading the legacy compiled resources by path (without importing
      the legacy GUI package), registered once for both backends (decided
      2026-11-21: the new GUIs use the legacy resources).
      `GUI_pydantic` from `GUI_new` by import rewriting
      (`pydantic_gui_source`). The functions generators redirect the GUI
      imports too (`set_plot_gui_icon`: `GUI_new.Resources` /
      `GUI_pydantic.Resources`). Tests: `Tests/New/test_generate_gui_new.py`.
      Check: the 375 modules of each package import (Qt offscreen); the only
      legacy module still loaded is `Classes._check` (from
      `Functions_new/Load/import_class.py`: `InitUnKnowClassError`).
- [x] (2026-11-22, reviewed) `-1` conventions and the GUI-specific legacy
      idioms: no pass needed in Step 10. No `-1` is assigned to a field in
      `GUI_new`: the `-1` are Qt "no index / no row" values, local default
      sentinels (`set_Wins_wire(Wins_wire=-1)`) or arithmetic. The legacy
      idioms used (`_set_None()` 44 calls, `copy()` 29, `init_dict` 15) are
      provided by both legacy layers (`LegacyClass`, `LegacyModel`) and run
      by the GUI tests, which pass on both backends. Their removal goes with
      the legacy layer (Step 17), as the 14 parent reads (`.parent`).
- [x] (2026-11-22) `import_class("pyleecan.Classes", ...)` in
      `Tools/WTreeEdit/TreeEditContextMenu.py` named the legacy package:
      `redirect_class_loader` (GUI generator) calls the class lookup of the
      backend (`Classes_new._import.import_class(name, prop_name)`,
      `Classes_pydantic._import` in GUI_pydantic); the unused loader import
      of `SWSlot` redirected as well.
- [x] (2026-11-22) Legacy imports left in the new code (functions
      generator): `Load/import_class.py` imports `InitUnKnowClassError` from
      `classes_common.errors` (`LEGACY_CLASS_REPLACEMENTS`),
      `femm_pyleecan` imports `NotImplementedYetError` from the shared
      errors (the method errors redirected in the functions as in the GUI).
      Left: `Functions_new/load_switch.py` (`from ..Classes.import_all import
      *`), a legacy registry imported by no new module: to drop from the
      functions generator (the class lookup replaces it).
- [x] (2026-11-22) `Gen_*` classes generated from `ClassInfo` (min, max,
      description) instead of the CSV files (`Generator/gui_generator.py`),
      so that they survive the Phase 2 removal of the CSV files:
      `write_gen_classes` (GUI generator) writes the 64 modules from the
      `gen_list.json` files, the metadata read in a new process
      (`widget_metadata`: the classes just generated). Checked against the
      modules of the legacy generator: same limits and help texts, except
      `Winding.is_reverse_wind` ("True to reverse...", the description of
      the new class, "1 to reverse..." in the CSV). The units are not used
      by the `Gen_` classes (set by the pages: `lf_x.unit = "m"`).
- [x] (2026-11-22) Validation errors: one contract whatever the backend
      (decided 2026-11-22: conversion in `LegacyModel`). The pydantic legacy
      layer re-raises the `ValidationError` as the legacy errors
      (`legacy_check_error`: `CheckMinError` / `CheckMaxError` /
      `CheckTypeError` with the legacy and dataclass message, named after the
      field also for a nested object; `TypeError` for an unknown constructor
      argument; `AttributeError` with the `FrozenError` message for an
      unknown attribute), the `ValidationError` chained as `__cause__`, on
      construction, assignment, `from_dict` and `model_validate`. The target
      base `PyleecanModel` keeps the `ValidationError` (Phase 2). Contract
      tests: `Tests/New/Cross/test_validation_errors.py` (910 float fields
      with limits or a wrong type: same error class and message on legacy,
      dataclass and pydantic). The error shown on the field: Step 17.
- [x] (2026-11-22) Dataclass backend: the assignment of an unknown
      attribute was accepted silently (`trapeze.unknown = 1`); legacy raises
      `FrozenError`, pydantic `AttributeError`. `LegacyClass` rejects it as
      `FrozenClass` (`AttributeError`, `FrozenError` message; the fields,
      `parent`, the private names and the existing attributes, e.g. a method
      replaced by a mock, can be set). Scan of the `self.x = ...` of
      `Methods_new` that are neither fields nor attributes of their class: 9,
      all false positives (helper exception and Elmer classes, `ModelBH`
      fields of its daughters) except `RuleComplex._set_fct_name`, see below.
- [x] (2026-11-22) `RuleComplex(fct_name=...)`: `other_to_P` /
      `P_to_other` are not set on both backends (the inlined
      `_set_fct_name` is not a wired custom setter; legacy sets them in its
      constructor). Unused by the new `convert_to_P` / `convert_to_other`
      (they call `rule_function_module`): the two assignments dropped from
      the method.
- [x] `Tests/New/GUI` generated against `GUI_new` / `GUI_pydantic` (2026-11-21:
      alias `backend_gui` in `Tests/New/_backend.py`, the `pyleecan.GUI` and
      `pyleecan.GUI_new` imports and `mock.patch` strings rewritten by the
      test generator). Run per file (the folder in one process crashes Qt
      on garbage collection, before and after; fixed 2026-11-22, see
      below), 6 files in parallel (noisy: the files share
      `Tests/Results`): dataclass 321 -> 453 passed, 222 ->
      122 errors, 25 -> 31 failed; pydantic 339 -> 440 passed, 244 -> 136
      errors, 24 -> 33 failed (legacy GUI -> backend GUI).
- [x] (2026-11-21) `test_DMachineSetup`, `test_SMachineType`, `test_SPreview`:
      the dynamic import `__import__(PACKAGE_NAME + ".GUI.Dialog...")` of
      `SMachineType` loaded the legacy GUI (legacy machine classes:
      `list.index` error), now redirected (`redirect_dynamic_imports`, GUI
      and pydantic GUI); the interface object pass (`redirect_femm_calls`)
      now rewrites the calls in the methods of the classes (GUI widgets) and
      keeps the names of the try-guarded imports bound (`draw_GMSH =
      gmsh_pyleecan.draw_GMSH`: gmsh availability check of `WMachineTable`,
      `NameError` before). The three files pass on both backends.
- [x] (2026-11-21) Hole and slot pages (`test_PHoleM53`, `test_PHoleM52R`,
      `test_PHoleMUD`, `test_SMHoleMag`, `test_PMSlot17`): the GUI caught the
      duplicate errors of the `Methods_new` packages (`Methods_new.slot.Slot.
      SlotCheckError`, not the base of the shared errors raised by the
      classes): the GUI generator imports the shared errors
      (`_redirect_shared_error_imports`). All pass on both backends.
- [x] (2026-11-21) `NewMachine` scenarios (Prius, Benchmark, Benchmark_NS,
      Railway, Zoe) pass on both backends (they hung on a `log_error`
      popup): (1) `DataND._set_values` wired (`WIRED_SETTER_SUBPACKAGES`
      += `scidatatool`, with `Data._set_normalizations`): the values are
      reshaped to the axes as legacy (`comp_mmf_unit` gave a (1600,) array
      instead of (1, 1600)); (2) `femm_pyleecan.as_dict` / `copy` /
      `compare` as the legacy handler (the handlers kept in
      `OutMagFEMM.handler_list` made the HDF5 save fail); (3)
      `modernize.alias_external_class_names`: `from matplotlib.patches import
      Circle` aliased `Circle_patches` (inlined in the `Circle` class it built
      a pyleecan Circle: `Circle(xy=...)` errors of `Shaft.plot`,
      `Circle.get_patches`). Side effects: `Tests/New/Methods` + `Functions`
      + `Plot`: 42 failures fixed per backend (`test_notch`,
      `test_get_polar_eq_SCIM`, the lamination plots), no new failure.
- [x] (2026-11-22) Qt crashes on garbage collection (access violation;
      the legacy GUI as well): `Tests/New/GUI` now runs in one process on
      both backends. Two causes, found with a `gc.collect()` after each
      test: (1) `FloatEdit(parent)` in the Qt Designer modules took the
      parent as its `unit` argument, so the line edit was built without
      parent, owned by Python and by its layout, and deleted twice when the
      dialog was collected (`GUI_LEGACY_FIXES` in `legacy_fixes.py`:
      `unit` keyword-only, applied by the GUI generator); (2) the pages
      replaced after `setParent(None)` were orphans freed by the collector
      inside a later Qt call (`retire_replaced_widgets`: `hide()` +
      `deleteLater()`). Result (whole folder, one process, clean
      `Tests/New/Results/GUI`): dataclass 652 passed, 1 failed, 3 skipped;
      pydantic 653 passed, 3 skipped. The regressions listed before
      (`test_PHoleM53`, `test_PHoleM52R`, `test_SMHoleMag`, `test_PHoleMUD`,
      `test_PMSlot17`, `NewMachine`) all pass.
- [x] (2026-11-22) `test_SMachineType.test_set_p_*` were flaky, legacy as
      well: the random `p` (3 to 99) equal to the default winding `p` (3)
      emits no `valueChanged`, `Zh` is not set. `TEST_FIXES` (test
      generator, `LegacyFix` of the copies): the value is changed when it
      equals the spinbox value. Checked with `uniform` forced to 3: legacy
      3 failed, both backends pass.
- [x] (2026-11-22) The GUI tests that write in `Tests/New/Results/GUI`
      failed when a previous run left its files (`assert not isfile(...)`,
      `FileExistsError`: `SPreview`, `SSimu`, `SWinding`, `NewMachine`):
      `Tests/New/conftest.py` empties `Results/GUI` at the session start
      (xdist controller only).
- [ ] Left: the stator winding flux plot of `SSimu` with one time step
      (`plot_2D_Data` label None, as legacy).
- [x] (2026-11-22, checked) The GUI calls of the logger chain (Step 9) and
      of the moved functions (Step 6, Step 8) are rewritten by the same
      passes: the 14 `get_logger(obj)` calls of `GUI_new` (`SSimu`,
      `DMatSetup`) use `classes_common.logger_context`, and no `GUI_new`
      module imports one of the 80 deprecated alias modules of
      `Functions_new`.
- [x] Decided (2026-11-21): both `GUI_new` (dataclass + dacite) and
      `GUI_pydantic` are kept, for the final backend comparison (Step 18:
      the same GUI scenarios run on each backend).

## Step 11: parent links, first pass

Parent reads found in the legacy methods on 2026-11-15:

| Package | Parent reads | Classes | Typical use |
|---|---|---|---|
| Geometry | 0 | 12 | none |
| Slot | 261 | 56 | slot or hole reads its lamination (`Rint`, `Rext`, `get_Rbo()`, `is_stator`, `get_label()`) |
| Machine | 142 | 19 | winding, conductor and end winding read the slotted lamination; bore and notch read the lamination |
| Simulation | 118 | 25 | a model reads the simulation, then the output (`self.parent.parent`) |
| Loss | 38 | 9 | loss models walk up to the machine or output |
| Output | 25 | 5 | sub-outputs read the `Output` |
| Optimization | 4 | 2 | |
| Functions | 3 files | | `check_parent`, `assign_femm_surface`, `get_logger` |

These reads follow five patterns:

1. A child reads its container's data: pass the container as an argument, or move
   the method onto the container.
2. A simulation model walks up to the simulation and output: pass the context
   explicitly (`run(output)`).
3. Labels (`self.parent.get_label()`): the caller passes the label.
4. Navigation helpers (`get_machine_from_parent`, `check_parent`): explicit arguments.
5. The logger chain: Step 9.

- [x] Script classifying every `self.parent` read of `Methods_new` by pattern,
      and by "mechanical" (the container is known from the call sites in
      `Methods_new`) or not: `Generator/ClassGenerator/New/parent_reads.py`
      (`python -m pyleecan.Generator.ClassGenerator.New.parent_reads`), tests
      `Tests/New/test_parent_reads.py`. Report (2026-11-21), reads per
      method of the class folders (the methods moved from Functions
      included; Step 9 removed the logger reads):

      | Package | Methods | logger | label | walk | check | container | other | Mechanical |
      |---|---|---|---|---|---|---|---|---|
      | electrical | 7 | 0 | 0 | 9 | 2 | 2 | 2 | 0 |
      | force | 1 | 0 | 0 | 2 | 1 | 0 | 0 | 0 |
      | loss | 26 | 0 | 0 | 50 | 2 | 19 | 0 | 0 |
      | machine | 45 | 0 | 1 | 28 | 39 | 69 | 11 | 0 |
      | magnetics | 3 | 0 | 0 | 2 | 1 | 2 | 0 | 0 |
      | output | 16 | 0 | 0 | 2 | 4 | 17 | 3 | 0 |
      | simulation | 18 | 0 | 0 | 13 | 11 | 7 | 21 | 0 |
      | slot | 151 | 0 | 78 | 0 | 69 | 62 | 57 | 45 |
      | structural | 8 | 0 | 0 | 7 | 3 | 5 | 0 | 0 |
      | **total** | 275 | 0 | 79 | 113 | 132 | 183 | 94 | 45 |

      Columns: `label` = `self.parent.get_label()`, `walk` =
      `self.parent.parent...`, `check` = `self.parent is (not) None`,
      `container` = `self.parent.<attr or method>`, `other` = the parent
      passed on. A method is mechanical when it is called only on a typed
      field of its container (`self.slot.get_surface_active()` in a
      `Lamination` method) or on `self` in its class family, never on an
      unknown receiver: the generator can then pass `self` as the
      container. Findings:
      - Slot: the 45 mechanical methods are the `get_surface_active` /
        `get_surface_opening` / `get_surface_wedges` / `comp_height_active`
        (labels and lamination reads), called by the lamination's
        `build_geometry`. Not mechanical: `plot_schematics` (51, user entry
        points), `build_geometry` (17) and `build_geometry_active` (14)
        (also called on unknown receivers: `slot.build_geometry()` in the
        functions and the tests), `get_Rbo`, `get_is_stator`,
        `is_outwards`. These need the optional argument with its fallback.
      - Simulation models (`run` of Electrical, Force, Loss, ...): pattern 2,
        `self.parent.parent` is the output; the call sites go through
        `Simulation.run`; one pass for all the `run` methods.
      - Loss models (`comp_loss*`): `self.parent.parent` is the simulation
        (machine, output); called by `Loss.comp_all_losses` on the items of
        `model_dict` (unknown receiver for the script): mechanical in fact,
        the container is the `Loss` object.
      - Machine: `Winding` (lamination reads), `Notch` / `Bore` (lamination
        reads), `EndWinding*` (`self.parent.parent` = the lamination),
        `Lamination.plot` and `get_label` (user entry points): optional
        argument with the fallback.
      - Output: sub-outputs (`OutMag`, `OutElec`, ...) read the `Output`.
Signature rule (decided 2026-11-17): the container becomes an **optional
argument with a parent fallback**, and the container is passed, not the
values read from it:

```python
def comp_height(self, lam: "Lamination | None" = None) -> float:
    lam = container_or_parent(self, lam, "lam")   # fallback: self.parent
    Rbo = lam.get_Rbo()
```

- Phase 1: the fallback is silent. Old calls (`slot.comp_height()`) keep
  working, so the legacy-derived tests and user scripts run unchanged and the
  parity stays measurable; the generator makes the new code (`Methods_new`,
  `Functions_new`) pass the container explicitly.
- Phase 2: the fallback raises a `DeprecationWarning` (the parent feature is
  going away); a later release removes the fallback and the parent links,
  and the argument becomes required.
- Every fallback goes through one shared helper (`container_or_parent`, in
  `classes_common`), so the Phase 2 warning is added in one place and every
  site is found by a search. Each site is also listed in
  [Phase 2 deprecations](#phase-2-deprecations).
- Step 16 may still narrow a method to plain values where it clearly helps.

- [x] Shared helper `container_or_parent(obj, container, name, depth=1)`
      (`classes_common/parents.py`, both backends): the given container,
      else the ancestor at `depth` (2 for `self.parent.parent`), None if the
      chain is broken. Tests: `Tests/New/test_container_or_parent.py`.
- [x] Generator passes, one pattern per increment (method, function and test
      generators), with unit tests and the parity tests unchanged; each pass
      reports the methods given a fallback argument (generated list, copied
      to [Phase 2 deprecations](#phase-2-deprecations)).
  - [x] Pass 1 (2026-11-21), `container_arguments.py`
        (`CONTAINER_ARGUMENTS`, `add_container_arguments`, in the method
        pipeline before the type hints; tests
        `Tests/New/test_container_arguments.py`): the slot methods
        `comp_height_active`, `get_surface_active`, `get_surface_opening`,
        `get_surface_wedges` take `lam: Lamination | Notch | None = None`
        (name decided 2026-11-21: `lam` for the container of a slot, notch
        included)
        (every override of the Slot family, with its docstring entry; the
        overrides reading `self.parent` read `lam = container_or_parent(self,
        lam, "lam")` once). The calls on a slot field of the container pass
        it (`self.slot.get_surface_opening(..., lam=self)` in `LamSlot`,
        `LamSlotM`, `LamSlotWind`, `LamSquirrelCage`,
        `self.notch_shape.get_surface_active(lam=self)` in `NotchEvenDist`);
        the calls on `self` inside these methods pass `lam` on. Other calls
        (`build_geometry_active`, functions, tests) use the fallback.
        `fallback_methods(gen_dict, methods_dir)` lists the methods given the
        argument. Checks: class, cross, Slot and Machine method tests as
        before (2 pre-existing failures: `test_notch`,
        `test_get_polar_eq_SCIM`, `Circle(xy=...)`), `ty` on
        `Methods_new/slot` unchanged (20).
  - [x] Pass 2 (2026-11-21): the models' `run(output=None)` (pattern 2,
        `depth=2`, `caller_value="output"`) for the Electrical, Magnetics,
        Force, Structural and Loss families (`Electrical`, `ElecLUTdq`,
        `Magnetics`, `Force`, `Structural`, `StructElmer`, `Loss`, `LossFEA`):
        `output = container_or_parent(self, output, "output", depth=2)`, the
        guards `self.parent is None` checked only without output (`output is
        None and self.parent is None`, same legacy errors), the assignment
        `output = self.parent.parent` dropped; `Simu1.run_single` passes its
        `output`. The pass also turns a one-line docstring into one with a
        Parameters section. Checks: class, cross, Slot / Machine / Simulation
        method tests as before (pre-existing failures: `test_simu_get_OP_array`,
        `test_VarParamSweep_fct_save_load` (pydantic), the two of pass 1);
        FEMM runs `test_FEMM_closed_slot`, `test_FEMM_LamSlotMultiWind` pass
        on both backends; `ty` unchanged (535 on the six packages).
  - [x] Pass 3 (2026-11-21): `Simu1.run_single(output=None)` (the output
        is the parent), `Simulation.run` passes its `results`
        (`ContainerArgument.callers`: explicit call sites on `self` passing
        a local). Checks: class, cross, Simulation method tests as before,
        FEMM run on both backends.
  - [x] Pass 4 (2026-11-21): the loss models' `comp_loss`,
        `comp_loss_freq`, `comp_loss_time`, `comp_loss_value` take `loss`
        (their `Loss` object, depth 1) and `output` (depth 3), given by
        `Loss.comp_all_losses` and `LossFEA.run` in their loops over
        `model_dict`. The pass now supports several container arguments per
        method (the deepest first; the chains it rewrites are not rewritten
        again), loop variables over a list or dict field as receivers, one
        docstring edit for all the arguments, `pass` for a dropped
        assignment alone in its block. `comp_coeff` left to the fallback (a
        local named `loss` in two of them; `self.parent.parent.machine` in
        `LossModelProximity` / `LossModelWinding`: Step 16). Checks: class,
        cross, method / function / plot tests as before; loss validation
        tests as before (`test_LossFEMM_Prius`: the known `KeyError:
        'overall'`, after FEMM and the loss models ran).
  - [x] Pass 5 (2026-11-21): `Slot.get_Rbo`, `get_is_stator`, `is_outwards`
        take `lam` too (added to the pass 1 spec): the pass 1 methods pass
        it on (90 `get_Rbo(lam=lam)`, 59 `is_outwards(lam=lam)`); the 467
        other calls in the slot methods (not given `lam`) use the fallback.
        Checks: as before; FEMM runs, `test_SWSlot`, `test_new_machine_Railway`
        on both backends; `ty` on `Methods_new/slot` unchanged (20).
  - [x] Pass 6 (2026-11-21): the slot geometry (`build_geometry`,
        `build_geometry_active`, `get_surface_wedge`) takes `lam` (the
        laminations pass `self`, the slot methods pass theirs on). Methods
        of `Methods_new` reading a parent: 275 -> 198 after passes 1-6
        (labels 79 -> 20, walks 113 -> 65, container reads 183 -> 156).
        Checks: as before; FEMM runs and GUI scenarios on both backends;
        `ty` on the slot package unchanged.
  - [x] (2026-11-22) No pass left: review of the remaining candidates
        (methods with a call site knowing the container,
        `parent_reads.classify_methods_new`; 198 methods, 0 mechanical):
        - Winding family (`Winding` 7, `WindingUD` 5): the lamination values
          are already arguments (`comp_Ntsp(Zs)`, `comp_connection_mat(Zs,
          p)`), the parent read only when they are omitted; the calls of
          `LamSlotWind` pass them. A `lam` argument would add nothing.
        - `Conductor`, `CondType22`, `EndWinding*`: read the winding and the
          lamination (`self.parent.Ntcoil`, `self.parent.parent.slot`), no
          call site in `Methods_new` with both: Step 16.
        - The inputs' `gen_input` (pattern 2, `simu` and `output`, called by
          `Simu1.run_single`): four different shapes (`isinstance` guard on
          the parent, base calls through the class `InputVoltage.gen_input(
          self)` / `super(type(self), self)`, the output read through a local
          `simu.parent`), not the rewritten pattern: by hand, Step 16.
        - GUI: the calls of the container-argument methods are on laminations
          (`get_Rbo`, `build_geometry` of `Lamination`) or the simulation,
          except `DXF_Slot` (`slot.get_surface_active()` with the lamination
          in a local `lam`): one site, by hand in Step 17.
  - [x] Left for Step 16 (done 2026-11-22; not mechanical): the `plot_schematics` of the
        slots (51, user entry points, no caller with the container), the
        machine package (winding, conductor, notch, bore, end winding: user
        entry points and calls on unknown receivers), the inputs'
        `gen_input`, the `comp_coeff` of the loss models, the sub-outputs
        reading the `Output`, the optimization and multi-simulation walks.
- [x] Report the reads left for Step 16: `parent_reads.py` (table above
      for the first run; after passes 1-6: 198 methods, see pass 6).

## Step 12: freeze

- [x] (2026-11-22) The "dynamic_imports", "loaders" and "static_imports"
      passes also run in the method generator (`modernize_names`): the class
      loads of `Methods_new` are static local imports under a guard comment
      (`modernize.LOCAL_IMPORT_GUARD`, "Local import: avoids circular
      imports"), which the class generator keeps local
      (`_has_method_body_import_guard`; without it the imports were hoisted
      and made import cycles). `_static_local_class_imports` accepts the
      legacy normalization names (`Norm_ref` -> `NormRef as Norm_ref`), and
      `_drop_guarded_header_duplicates` removes a guarded local import the
      class header already makes. Also: the method errors imported from the
      shared errors (19 modules `from ....Methods import ParentMissingError`),
      the load and save functions no longer deferred (`VarLoad` imported the
      legacy `Functions.load.load_init_dict`, which loads legacy classes),
      `load_switch.py` (legacy class registry) dropped from the functions
      generator. Generated classes: unchanged except the guard comment lines
      (68 methods) and one redundant local import of `Slot` in `SlotUD2`
      removed; `VarLoad` imports the new loader. `Methods_new`: no
      `import_class("pyleecan.Classes", ...)`, no legacy import left, except
      two dynamic imports `__import__("pyleecan.Classes.Norm_vector")` in
      `Data1D.get_values` / `DataLinspace.get_values` (the local name `module`
      is reused, the pass skips it; the class generator converts them): by
      hand after the freeze.
      The "normalizations" pass stays in the class generator: in
      `Methods_new` the normalization classes keep their legacy local names
      (`Norm_ref`), bound to the new classes.
- [ ] Remove the compatibility shim of the class generator
      (`_read_method_source`: `to_legacy_names`). Tried 2026-11-22: without
      it the generation fails (the normalization rename pass rejects the
      renamed imports: "Cannot safely rename a non-normalization import";
      the relocation of the class imports is not idempotent:
      `material.material.material`). The passes of the class generator
      assume the legacy names: removing the shim means reworking them. Not
      blocking the freeze: the class generator reads the frozen
      `Methods_new` through the shim, as long as the hand-written code keeps
      the forms it translates (imports of `Classes_new` / `Functions_new`).
- [x] (2026-11-22) No legacy object built in `Methods_new`:
      `SlotUD2._set_split_active_surf_dict` and `VarLoad._set_OP_matrix` use
      the class lookup of the backend (`Classes_new._import.import_class`) and
      `Functions_new.load.load_init_dict`.
- [x] (2026-11-22) Parity baseline, `Tests/New/Methods` per package (and
      the legacy `Tests/Methods` as reference), after the Step 12 passes:

      | Package | legacy | dataclass | pydantic |
      |---|---|---|---|
      | Converter | 49 passed | 49 passed | 49 passed |
      | Frame | 5 passed | 2 passed, 3 failed | 2 passed, 3 failed |
      | Geometry | 282 passed | 282 passed | 282 passed |
      | Import | 28 passed | 28 passed | 28 passed |
      | Machine | 79 passed | 79 passed | 79 passed |
      | Mesh | 42 passed, 6 skipped | same | same |
      | Simulation | 43 passed, 4 skipped | 42 passed, 1 failed | 41 passed, 2 failed |
      | Slot | 1052 passed | 1052 passed | 1052 passed |

      Failures: `FrameBar.comp_surface_*` call the legacy custom getter
      `self._get_Rint()`, absent from the new classes (Step 13);
      `test_simu_get_OP_array` (both: a list given to `OP_matrix`, the
      legacy setter converted it) and `test_VarParamSweep_fct_save_load`
      (pydantic: `XOutput.output_list` with None), known since Step 11.
- [ ] Compare the method results between backends (Step 4 item): the tests
      above check each backend against the expected values; a direct
      comparison of the outputs is left to Step 18.
- [x] (2026-11-22) Freeze mechanism (decided 2026-11-17: all at once, since
      Steps 13–17 cover every package): all 19 sub-packages in
      `FROZEN_PACKAGES` (`generate_methods_new.py`); the hand-written modules
      in `HAND_WRITTEN_FUNCTION_MODULES` (`generate_function_new_classes.py`,
      decided 2026-11-22: the parent readers `check_parent.py`,
      `get_logger.py`, `FEMM/femm_pyleecan.py`; the functions generator
      keeps writing the others and the deprecated aliases, and checks that
      the listed modules exist); `GUI_new` frozen (`GUI_NEW_FROZEN` in
      `generate_gui_new.py`: only its `Gen_*` modules, generated from
      `ClassInfo`, and `GUI_pydantic` are written). Tests:
      `Tests/New/test_freeze.py`; checked by hand: a marker added to a
      module of each frozen area survives the three generators.
- [x] (2026-11-22) Full regeneration: all generated files unchanged by the
      freeze.
- [x] (2026-11-22) CLAUDE.md: `Methods_new`, `GUI_new` and the hand-written
      `Functions_new` modules edited by hand; the class generator still reads
      `Methods_new` (through the shim).
- [x] (2026-11-22) After the freeze, by hand: the two dynamic imports
      `__import__("pyleecan.Classes.Norm_vector")` of `Data1D.get_values` /
      `DataLinspace.get_values` are static local imports of `NormVector`
      (the class generator already rewrote them); the `DXF_Slot` /
      `DXF_Hole` dialogs pass their lamination to the slot / hole plots and
      the slot active surface.

## Step 13: custom property setters and getters

Legacy classes with their own property setter or getter methods, inlined in
the new classes but not wired to the fields (a dataclass or pydantic field has
no property). The `slot` ones (`SlotW11`/`SlotW11_2`/`SlotW23._set_W3`,
`SlotUD2._set_split_active_surf_dict`) are wired by the legacy layers
(`WIRED_SETTER_SUBPACKAGES`, `classes_common/custom_setters.py`).

- [x] (2026-11-22) `ParamExplorer._set_getter` / `_set_setter`,
      `DataKeeper._set_keeper`, `VarLoad._set_OP_matrix`: wired by the legacy
      layers (`WIRED_SETTER_SUBPACKAGES` += `simulation`) and rewritten by
      hand in `Methods_new`: the function setters only expand the `"simu.x.y"`
      path into the lambda source (`classes_common.functions.
      legacy_function_source`) and assign the field, which keeps a
      `SourceFunction` (lambda source, or a `.py` path, `"<PARAM_DIR>/..."`
      wildcards resolved by `resolve_wildcard_path`; `np`, `sqrt`, `pi` usable
      in the lambdas); `_set_OP_matrix` assigns the field (the layer validates
      it and sets the parent). The pydantic constructor validates the other
      fields first and then assigns the custom-setter fields through their
      setter (as the legacy constructor).
      Found on the way (`test_copy_out` and `test_VarParamSweep_fct_save_load`
      now pass on both backends):
      - The parent links are set only on the fields holding Pyleecan objects
        (`holds_pyleecan_objects`): `ParamExplorerSet.value` (`list[Any]`)
        set the parent of its `InputCurrent` items (TypeError of the parent
        rules), the legacy setters did not.
      - The dumps in a field of plain values (`list[Any]`, e.g.
        `OutMagFEMM.handler_list`) are loaded on both backends
        (`load_serialized_items` in `LegacyModel`); the class lookup loads the
        support class `_FEMMHandler` (`class_lookup.SUPPORT_CLASSES`).
      - `LegacyModel`: a list of objects accepts None items, as the legacy
        setters (`XOutput.output_list = [None] * nb_simu`).
      Tests: `Tests/New/Classes/test_custom_setters.py`.
- [x] `DataND._set_values`, `Data._set_normalizations` (2026-11-21): wired by
      the legacy layers (`WIRED_SETTER_SUBPACKAGES`: `scidatatool`).
- [x] (2026-11-22, checked) `DataND._get_field` / `_get_freqs`,
      `Winding._get_phase_id`: not property getters, private methods called
      explicitly; nothing to do.
- [x] (2026-11-22) `FrameBar.comp_surface_bar` called the legacy property
      getter `self._get_Rint()` (AttributeError): `self.Rint` (hand edit).
      `Tests/New/Methods` per package now passes on both backends as legacy
      (1580 passed).
- [x] `RuleComplex._set_fct_name` (2026-11-21): no longer needed, the
      conversions read the rule functions from the static registry when
      they run (`legacy_fixes`: `convert_to_P`, `convert_to_other`).

For each: an explicit conversion (field validator, or a method building the
value), the same in both backends.

## Step 14: type hints, second pass

Conventions: class annotations use imports under `if TYPE_CHECKING:` (lazy
annotations of Python 3.14, no `from __future__ import annotations`, which the
class generator does not inline); no runtime import, so no cycle and the
backend import rewriting keeps working.

Coverage of the first pass (parameters / returns hinted, `ty` diagnostics;
simulation, loss, output and magnetics after the #751 merge):

| Package | Parameters | Returns | ty |
|---|---|---|---|
| geometry | 135/164 | 125/131 | 21 |
| slot | 832/886 | 657/694 | 20 |
| material | 19/19 | 12/12 | 2 |
| machine | 445/458 | 321/337 | 38 |
| simulation | 92/104 | 83/92 | 73 |
| loss | 45/45 | 35/35 | 64 |
| output | 101/124 | 59/82 | 83 |
| optimization | 16/41 | 8/17 | 65 |
| converter | 77/95 | 86/100 | 26 |
| electrical | 35/46 | 41/46 | 143 |
| magnetics | 58/70 | 16/18 | 159 |
| force | 11/21 | 5/9 | 68 |
| structural | 9/23 | 12/16 | 19 |
| mesh | 205/248 | 87/113 | 44 |
| post | 2/3 | 2/3 | 5 |
| elmer | 1/11 | 7/17 | 5 |
| import_data | 12/14 | 17/19 | 5 |
| gui_option | 4/4 | 6/6 | 0 |
| scidatatool | 318/398 | 26/78 | 32 |

Recurring causes, to solve once where possible:

- [x] (2026-11-22) Methods of the daughters not declared on the base class:
      declared for the type checkers only (`TYPE_CHECKING_MEMBERS`, class
      generator: an `if TYPE_CHECKING:` block of the base class body, methods
      with generic arguments, attributes as properties so that a checker
      does not take them for dataclass fields; nothing at runtime, Python
      3.14 skips the block): `Machine` (`stator`, `rotor`), `Lamination`
      (`winding`), `Data`, `Line`, `Arc` (`comp_radius`, added with the
      geometry review), `Solution`, `Mesh`, `Simulation` (the
      models of `Simu1`), `ImportMatrix`, `OutInternal`. Test:
      `Tests/New/test_type_checking_members.py`.
- [x] (2026-11-22) Optional fields, first part: a field whose default is an
      object or a container (empty CSV value) is no longer annotated
      `X | None` (`machine: Machine`); the legacy layers still accept None.
- [x] (2026-11-22) Optional fields used without check, the rest (fields
      defaulting to None): explicit check raising the new shared
      `FieldMissingError` (`classes_common/errors.py`, written by the class
      generator next to `ParentMissingError`; message "`<Class>.<field>` is
      None: <what is missing>") instead of the `AttributeError` /
      `TypeError` on None. Only the error type changes, nothing that worked
      breaks. 29 methods: `OutMag.Phi_wind` / `B` / `meshsolution` /
      `axes_dict` / `internal`, `OutElec.Us` / `OP` / `PWM` / `axes_dict`,
      `OutForce.AGSF` / `Rag`, `OutGeo.stator` / `rotor` / `axes_dict`,
      `OutGeoLam.BH_curve`, `Simulation.mag` / `elec`, `MeshSolution.group`
      (loss models), `OutLossModel.coeff_dict`, `LUT.simu.var_simu`,
      `LUT.get_eec()` (`EEC_SCIM.update_from_ref`); `LUTdq.comp_MTPA` reads
      the equivalent circuit once. `ref_simu` of the
      `generate_simulation_list` methods (VarSimu, VarParamSweep,
      VarLoadCurrent, VarLoadVoltage) is a required parameter (its None
      default always failed; `VarSimu.run` passes it). Existing checks (`ValueError` / `Exception` of the
      loss models) kept. Left: fields of objects built just before
      (`ElementMat.indice` in `get_FEMM_mesh_results`, `DataND.axes` of a
      `dqh2n` result), local variables and matplotlib returns (review list).
      Test: `Tests/New/test_field_missing_error.py`.
- `ty` on `Methods_new` (2026-11-22): 989 at the start of Step 14 -> 758
      (annotations) -> 620 (base class declarations). By rule:
      unresolved-attribute 190, invalid-argument-type 175, not-subscriptable
      75, invalid-return-type 53, unsupported-operator 36, unknown-argument
      25, invalid-assignment 24. Then -> 580 (explicit `SourceFunction` in
      the VarSimu / VarLoad methods) -> 548 (`OutLossModel` operators).
      Largest groups left: `DataND` (49, mostly the too narrow hints of the
      SciDataTool plot functions), `EEC_SCIM` (30), `MagElmer` (27),
      `OptiGenAlgNsga2Deap` (26), `MagFEMM` (26), `LUTdq` (22). Then -> 465
      (`FieldMissingError` checks) -> 464 (required `ref_simu`) -> 452
      (implicit `None` returns) -> 439 (geometry review) -> 368 (return hints, legacy
      bugs) -> 287 (2026-11-28: machine, slot, simulation, loss, converter,
      import_data, output, force, structural, post reviewed).
- [x] (2026-11-22) Implicit `None` returns (12, none left), by case:
      - unreachable last case written as `else` (no behaviour change):
        `Segment.intersect_line` (`inter_line_line` returns 0, 1 or 2
        points), `LamSlotMag.get_magnet_by_label` (both matrices None
        returned first), `SlotW23.get_H1` (second `H1_is_rad` test dropped);
      - missing `return` of the legacy (fixed, the value was lost):
        `LamSquirrelCage.plot_schematics_scr` (`is_default`),
        `HoleM52R.plot_schematics` (the two recursive calls, and
        `return fig, ax` at the end, as `HoleM52`);
      - unsupported case, explicit error instead of None:
        `SlotW14` / `SlotW29.comp_surface_opening` / `comp_surface_wedge`
        (`wedge_type` other than 0 and 1: `NotImplementedError`, as
        `Slot.get_surface_wedges`), `SlotW15.comp_surface_opening` (inward
        slot: `S15InnerError`, as `SlotW15.check`),
        `HoleUD.comp_surface_magnet_id` (index without `magnet_<i>` key:
        `ValueError`);
      - None kept, typed: `Frame.plot` returns `tuple[Figure, Axes] | None`
        (a frame without height is not plotted).
      Test: `Tests/New/test_implicit_none_returns.py`.

Review list by package (behaviour or class definition to decide):

- Geometry:
  - [x] (2026-11-22) `get_patches` (Circle, PolarArc, SurfLine, Trapeze):
        `"--" in edgecolor` after a defaulting that ty could not follow, one
        `if edgecolor is None:` (same behaviour);
  - [x] (2026-11-22) `Segment.intersect_line` implicit `None` return;
  - [x] (2026-11-22) `SurfLine.get_patches` without lines returned a bare
        `Polygon([])` for `list[Polygon]` (and an empty `Polygon` raises
        `ValueError`): returns `[]`;
  - [x] (2026-11-22) also in the package: `Arc` / `Segment.intersect_obj`
        (`comp_radius` of the daughters: declared on `Arc` in
        `TYPE_CHECKING_MEMBERS`, `cast` after `other.is_arc()`),
        `Surface.draw_FEMM` (`FEMM_dict`, and `BC_dict` when a line has a
        boundary condition, `None` defaults: `ValueError`). `ty` clean on
        `Methods_new/geometry`. Test: `Tests/New/test_geometry_review.py`.
- Slot:
  - [x] (2026-11-22) implicit `None` returns: `SlotW14`/`SlotW15`/`SlotW29.comp_surface_opening`,
        `SlotW14`/`SlotW29.comp_surface_wedge` (`wedge_type` other than 0 and 1),
        `SlotW23.get_H1` (second `if self.H1_is_rad` always true),
        `HoleUD.comp_surface_magnet_id` (unknown label), `HoleM52R.plot_schematics`;
  - [x] (2026-11-22) `Hole.plot`: `mag_surf` stays `None` when no magnet
        surface matches its label (an `AttributeError` followed): explicit
        `ValueError`;
  - [x] (2026-11-22) `HoleM52R.plot_schematics`: `ax.get_legend()` may be
        `None`: removed only when there is one.
- Material:
  - [x] (2026-11-28) `ModelBH.fit_model` (after the Step 5 fix).
        No diagnostic left.
- Machine:
  - [x] (2026-11-22) `Winding.export_to_csv`, `WindingUD.import_from_csv`:
        `file_path` required (its `None` default always failed, as
        `ref_simu`; every caller passes it);
  - [x] (2026-11-22) `LamHole`/`LamHoleNS._plot_arrow_mag`: explicit
        `ValueError` when no magnet surface matches, `plt.gca()` when `ax`
        is `None`;
  - [x] (2026-11-28) `LamSlotMag.get_all_mag_obj`: optional `mat_type`/`mag` fields assigned
        without check;
        No diagnostic left.
  - [x] (2026-11-22) implicit `None` returns: `Frame.plot`, `LamSquirrelCage.plot_schematics_scr`,
        `LamSlotMag.get_magnet_by_label`;
  - [x] (2026-11-22) legacy bugs found by `ty` (`TypeError` when run):
        `LamSlotMultiWind.plot_mmf_unit` passed `r_max` / `fig` to
        `LamSlotWind.plot_mmf_unit`, which takes neither (now: passes
        `save_path`, `is_show_fig`, `machine`, returns the figure);
        `SlotUD2.build_geometry_active` passed `is_simplified` to
        `Slot.build_geometry_active` (dropped, `lam` passed on);
        `Machine.get_color_legend_from_surface` hinted `tuple[str | None,
        str | None]`; `WindingSC.comp_periodicity` with a `None`
        periodicity. `ty` on `Methods_new`: 439 -> 397.
  - [x] (2026-11-22) more legacy bugs found by `ty` (fail when run):
        `ForceTensor.element_loop` used `np.float` (removed from numpy);
        `Output.print_memory` named `Output` without importing it
        (`NameError`); `LUT.set_default_simulation` called a missing
        `VarLoadCurrent.set_OP_matrix_obj` (now sets the `OP_matrix`
        field); `EEC_SCIM._comp_Lm_FEA` gave `Id_ref` / `Iq_ref` / `N0` /
        `felec` to `InputCurrent` (older API: now `OP=OPdq(...)`). Return
        hints fixed: `ElmerResultsVTU.build_meshsolution` (`MeshSolution`),
        `ElmerResults.load_data` (`bool`), `ImportMatrixXls.get_data`
        (`ndarray | tuple[ndarray, dict]`); the `VectorField` methods build
        `type(self)(...)` (they named their own class, defined only once
        inlined). `ty` on `Methods_new`: 397 -> 380.
  - [x] (2026-11-22) return hints of the legacy docstrings that did not
        match the code: `MagElmer.gen_elmer_mesh` / `get_meshsolution`
        (success flag `bool`), `MagFEMM.build_MS_sliced` (`MeshSolution`),
        `MeshMat.find_element` and the `get_axes_list` of the solutions
        (pair of lists), `DataND._extract_slices` (values and axes dict),
        `orthogonal_mp(n_coefs: int | None = None)`; `ElementMat` /
        `NodeMat.is_exist` return a Python `bool`. `ty` on `Methods_new`:
        380 -> 368.
  - [x] (2026-11-28) `LamSlotWind.comp_mmf_unit`: lists given to ndarray fields of `Data1D`;
        `LamSlotWind.plot`: lists for `FancyArrowPatch` positions (tuple);
        `Machine.plot_anim_rotor`: `Patch.xy`.
        Done: the list values as arrays (the legacy setter converted them),
        `comp_mmf_unit` without `Na` / `Nt` keeps the Input defaults (it gave
        None to `Na_tot` / `Nt_tot`, accepted by the legacy layer only), arrow
        points as tuples, rotor patches through `Polygon.set_xy`.
- Simulation:
  - [x] (2026-11-28) `ParamExplorer` (`getter`, `setter`), `DataKeeper` (`keeper`): str
        given to callable fields (Step 13);
        No diagnostic left (Step 13 conversions).
  - [ ] `VarParamSweep.generate_simulation_list`: `init_dict=` constructor
        argument (legacy layer only);
  - [x] (2026-11-22) optional fields used without check:
        `VarSimu.set_reused_data` (`output.mag.internal`,
        `output.simu.elec`): explicit errors; `generate_simulation_list`:
        `ref_simu` required;
  - [x] (2026-11-22) `Input.comp_axis_angle` / `comp_axis_time`: a `None`
        periodicity means none (`per = 1`, `is_antiper = False`) instead of
        a `TypeError` on `None > 1`;
  - [x] (2026-11-28) `InputCurrent.gen_input`: lists given to ndarray fields;
        `get_ref_simu_index`: `int | None` returned (hint fixed
        2026-11-22, `VarLoad` and `VarSimu`).
        Done: arrays; `axis_data` hinted `dict` ({axis name: values}) in the
        SciDataTool getters and `read_input_strings` (documented list /
        ndarray); `Data` declares `get_axis_periodic`; `comp_axes` with a None
        periodicity; `comp_axis_phase` returns `Data | None`;
        `run_multisim_step` returns `Output | None` (None on a failed step).
- Loss:
  - [x] (2026-11-28) optional fields used without check: `LossModelBertotti` /
        `LossModelSteinmetz.comp_coeff` (`mat_type.mag.LossData.get_data`);
        done 2026-11-22: `Loss.comp_axes` and `Loss.comp_all_losses`
        (`FieldMissingError` when `get_meshsolution()` gives None;
        `comp_all_losses(axes_dict=None)` reads `OutLoss.axes_dict`, which
        it subscripted as None before);
        No diagnostic left.
  - [x] (2026-11-28) private matplotlib `Axes._get_lines` (`comp_coeff` plots);
        Done: the colors of `rcParams["axes.prop_cycle"]`. Also: `LossModelJoule`
        / `LossModelWindagePyrhonen.comp_loss_freq` documented two returned
        values, they return three (density, dict by contribution, freqs);
        `comp_kseg` passes the rotor to the slot and hole surfaces (fallback)
        and raises a `TypeError` for a hole without magnet; `HoleMag` declares
        `comp_surface_magnet_id`.
  - [x] (2026-11-28) `LossFEA.run`: ty narrows `self.model_dict` to the type of the dict
        literal assigned, then rejects `LossModelMagnet` (ty quirk, field typed
        `dict[str, LossModel]`).
        No diagnostic left.
- Output:
  - [x] (2026-11-22) `OutLossModel.__add__`/`__radd__`/`__sub__`/`__rsub__`:
        `other: OutLossModel | dict | int` (0: `sum()` start value, returns
        self; another int: TypeError), `isinstance` branches instead of
        `try`/`except AttributeError`. Kept from legacy: `0 - model` returns
        `model` (not its opposite);
  - [x] (2026-11-28) `OutElec.get_electrical`: str keys checked as indices;
        Done: `data_dict` documented `str`, it is a dict. Left: the `dqh2n` of
        `DataTime` / `DataFreq` chosen at run time (ty sees both).
  - [ ] `OutMag.store`, `OutForce.store`, getters: optional fields used without
        check; `plot_B_mesh`: decorated `plot_mesh_field` (ty: missing `self`).
  - [x] (2026-11-28) the other output diagnostics: `OutLossModel` operators
        with a `coeff_dict` None (no coefficients instead of an
        AttributeError), one label for the loss mesh solutions
        (`OutLoss.get_meshsolution`, `OutLossModel.get_mesh_solution`), the
        None returns hinted (`get_fund_harm` of a DataND, `comp_torque_MT`,
        `LUTdq.get_Lm_dqh` / `get_Phi_dqh_mag_mean` / `get_index_open_circuit`),
        `np.size` for the currents scalar or array (`interp_Phi_dqh`,
        `interp_Tem_rip_dqh`); `LUT.set_default_simulation` converts its
        ndarray with `VarLoad._set_OP_matrix` (the target model does not wire
        the Step 13 setter). Left: `plot_B_mesh` (decorated plot function,
        optional titles), `XOutput.plot_multi`, `LUTdq.comp_MTPA` (deprecated,
        older EEC API).
- Force, structural, post:
  - [x] (2026-11-28) legacy bug: `ForceTensor.comp_force_nodal` appended to
        `meshsolution.solution`, which `MeshSolution` does not have (its
        `solution_dict`): `add_solution`; a `TypeError` for a mesh other than
        `MeshMat`; `element_loop` checks the connectivity it reads.
        `StructElmer`: materials by section ID in a dict, the Elmer output
        stream checked, a None rotor periodicity means none (`gen_mesh`).
        `PostPlot.run` reads the fundamental harmonics of a plotted DataND only.
        Left: the numpy overloads of `element_loop`, the section IDs typed
        `int | None` (`gen_case`).
  - [ ] **To decide**: `PostLUT.run` sets the sub-outputs of the LUT and of
        its outputs to None to make the saved LUT smaller (`LUT.elec = None`,
        `out.struct = None`), but these fields are not optional in the target
        model (an object default, not `X | None` since Step 14; only the
        legacy layer accepts None). Options: type them `X | None` again
        (Output, OutElec, OutMag, OutStruct, OutForce, OutLoss), or clear them
        with empty objects (`OutMag()`), or a `clean` method per sub-output
        (as `OutMag.clean(clean_level)`).
- Optimization:
  - [ ] `OptiGenAlgNsga2Deap` / `OptiBayesAlgSmoot` (`solve`, `plot_pareto`,
        `create_toolbox`): untyped DEAP/SMT objects, optional fields,
        `init_dict=` constructor argument.
- Converter:
  - [x] (2026-11-28) `convert_hole_to_P`: optional `hole` list and `other_dict` entries used
        without check; `convert_slot_to_P`: `init_dict=` constructor argument,
        `wedge_mat` assigned on an optional slot;
        No diagnostic left. Found: `convert_slot_to_P` named
        `type(slot).name` (AttributeError for a Wound_Space wedge): `__name__`.
  - [x] (2026-11-28) `add_rule_winding`: dict with bool keys given to `dict[str, Any]`.
        Done: `param_dict={"lam_name": lam_name}` (bool key; unused by
        `winding_layer`).
- Electrical:
  - [ ] `Electrical.gen_drive`: input built with `type(output.simu.input)(...)`
        (ty false positive).
- [ ] Other packages (electrical, magnetics, force, structural, mesh,
      scidatatool...): review their diagnostics, mostly the recurring causes.

Then:

- [x] (2026-11-22) `py.typed` marker (`src/pyleecan/py.typed`).
- [ ] Checker made stricter step by step.
- [ ] **To decide**: the `init_dict=` constructor argument in `Methods_new`
      (legacy layer only, 14 sites: `type(surf)(init_dict=surf.as_dict())`
      copies in `build_geometry`, `get_polar_eq`, the `ParamExplorerSet` /
      `LamSlotWind` conversions, the custom setters of `Data` / `VarLoad` /
      `SlotUD2`): target replacement `model_copy(deep=True)` for the copies
      and `X.model_validate(obj.model_dump())` for the conversions, or kept
      until Phase 2 removes the legacy layer.

## Step 15: utility functions

First audit (2026-11-15, from imports): 26 of the 145 legacy `Functions`
modules are used by a single class (17 after review, Step 6), and 41 modules
are imported by no class, function or GUI module. Step 8 sorts them by
generator; this step finishes by hand what the generator could not do.

- [ ] Finish the module targets of Step 8 that need hand changes.
  - [x] (2026-11-22) rule functions: `self` -> `rule` (Step 8 item).
  - [x] (2026-11-22) `LUTdq.comp_MTPA` (Step 8 item): written for an old
        vectorized EEC API (`comp_parameters(machine, OP, Tsta, Trot,
        Id_array, Iq_array)` returning the parameters, `solve(eec_param)`);
        the current `EEC_PMSM.comp_parameters()` / `solve()` take one
        operating point from the EEC fields. Deprecated (decided): the
        method warns (`DeprecationWarning`), removed in Phase 2 with its
        alias `Functions.Electrical.comp_MTPA`. Test:
        `Tests/New/test_comp_mtpa_deprecated.py`.
  - [ ] `path_tools.rel_file_path` (Step 8 item): decision of the maintainer.
- [ ] Complete the type hints of the utility functions (from the Step 8 draft).
      `ty` on `Functions_new`: 510 (2026-11-22) -> 357 (SciDataTool plot
      fixes).
  - [x] (2026-11-22) legacy bugs of the Functions modules fixed by the
        functions generator: `FUNCTION_LEGACY_FIXES` (`legacy_fixes.py`,
        {module path in Functions: fixes}, applied when the module is
        read). SciDataTool `plot_2D` / `plot_3D` / `plot_4D`: figure built
        when no axes are given (a figure without axes left `ax` None),
        taken from the axes when only the axes are given (`fig.savefig` /
        `show` / `colorbar` on None); `plot_3D` stem: `matplotlib.cm.get_cmap`
        (removed in matplotlib 3.9) -> `matplotlib.colormaps.get_cmap`;
        `ax.xscale` / `yscale` (AttributeError) -> `set_xscale` /
        `set_yscale`; `ax.zscale("log")` removed (no such method, and Zdata
        is already in dB). Test: `Tests/New/test_function_legacy_fixes.py`.
  - Left in the plots (matplotlib typing): `Axes3D` members on `ax: Axes`
    (3D plots), `Axes.get_figure()` typed optional, `set_xlim` with lists.
  - [x] (2026-11-22) `femm_pyleecan` (hand-written) 68 -> 7: `get_mesh_param`
        `label_dict: dict` (it said `str`), `lam_mesh_dict = {}` without
        lamination (was None); the drawing path takes the `OutElec`
        currents as `DataND | None` (passed through, not used to draw; the
        update functions keep `ndarray`), `lam_dxf: DXFImport | None`,
        `comp_FEMM_Phi_wind -> np.ndarray`, `_get_radius_boundary` on
        `Lamination`; wedge without material: `FieldMissingError`.
        `TYPE_CHECKING_MEMBERS`: `Lamination` (`slot`, `get_Zs`,
        `get_magnet_number`, `get_hole_list`), `Conductor`
        (`comp_surface_active`), `Notch` (`get_key_Ox_radius`);
        `LamSlot` / `LamSlotMulti.get_Zs -> int` (was `float`). Left: the
        legacy `is_eddies = 0` given as bool, `Lamination(init_dict=...)`
        (`init_dict` item of Step 14), `comp_periodicity_geo` typed
        `int | None`. `ty` on `Functions_new` 357 -> 265.
  - [x] (2026-11-22) `gmsh_pyleecan` 52 -> 27: wrong documented types
        overridden (`type_hints.py`): `get_air_box(machine: Machine)` (said
        `float`), returns of `_find_lines_from_point` (list),
        `_find_point_tag` (`int | None`, x, y), `_find_points_from_line`
        (list); `Surface` declares `get_lines` / `comp_surface` of its
        daughters (`TYPE_CHECKING_MEMBERS`). Left: the nested gmsh dicts
        (untyped values: `in` and `update` on unions). gmsh tests 18
        passed. `ty` on `Functions_new` 265 -> 237.
  - [x] (2026-11-22) SciDataTool and Save utilities, 237 -> 206: overrides
        (`type_hints.py`) for wrong documented types
        (`change_referential_waveform(angle0: ndarray)`, `save_json`
        `class_to_split: tuple`), missing returned values
        (`integrate_local_pattern`, `filter_spectral_leakage`) and returns
        depending on flags typed `Any` until overloads (`union1d_tol`,
        `unique_tol`, recursive `split_obj_dict`). Legacy bug
        (`FUNCTION_LEGACY_FIXES`, also applied to the modules read by a
        merge): `n2dqh` without `phase_dir` called `get_phase_dir(Z_n)`
        without the current direction (TypeError, also in legacy): explicit
        `ValueError` (`DataTime.n2dqh` computes `phase_dir` first). The
        overrides do not apply to the annotated legacy signatures (`omp`).
  - Checked, not bugs: `distutils.spawn` (setuptools shim), the
    `matplotlib.cm.get_cmap` import of `init_environment` (fallback of a
    try), `np.trapz` (fallback to `np.trapezoid`).
  - Found: `Tests/New/Functions/test_save_load.py` does not collect
    (`InitUnKnowClassError` no longer in `classes_common.check`), before
    this step too.
  - Left (206 diagnostics, 2026-11-22), not mechanical: the 3D plots read
    `Axes3D` members on `ax: Axes` (~60, local narrowing or an
    `Axes | Axes3D` hint); the rule functions read the fields of the slot
    or hole they just set through `machine.rotor.slot: Slot` /
    `Lamination.hole` (38, local narrowing per rule); the nested gmsh
    dicts (27); the vendored `_swat_em` / `_smoot` (26, not ours); the
    annotated legacy signatures of `omp` (`n_coefs: int = None`, returns);
    `winding_layer.P_to_other` (empty body documented `dict`).
  - [x] (2026-11-28) `ty` on `Functions_new` 205 -> 126, through the
        functions generator (`FUNCTION_LEGACY_FIXES`, `type_hints.py`):
        - 3D plots (`plot_3D`): the stem, surf and 3D label branches check
          their axes are `Axes3D` (built by `init_fig(is_3d=True)`; 2D axes
          raised an AttributeError), the SciDataTool plots raise a
          `ValueError` when the given axes are in no figure;
        - converter rules (16 modules, `_RULE_OBJECTS`): the converted slot,
          hole or notch is read once and cast to its class for the checkers
          only (no runtime check: the SlotM12 rule is also applied to a
          SlotM15 in the tests, the rules only need the fields), its
          methods get the lamination (`_comp_point_coordinate(lam=...)`,
          `get_H1(lam=...)`: parent fallbacks before);
        - `omp` annotated signatures (`n_coefs: int | None`, the returned
          tuples), the undersampled axes need their values;
        - SciDataTool `symmetries` indexed after their key check; FEMM
          `is_eddies = False` (given to bool parameters), a None lamination
          periodicity means none (`femm_pyleecan`, hand-written);
          `load_array` returns None without shape header, `comp_loss_joule`
          takes an `OPdq`; `axis_data` is a dict (`read_input_strings`),
          `plot_2D` takes a list of x arrays.
        Left (126): the vendored `_swat_em` / `_smoot` (27), the nested gmsh
        dicts (27), matplotlib typing of the 2D / 4D plots (limits as
        lists, legends, tick labels), `init_environment` (matplotlib
        fallback imports), `dqh_transformation` normalizations, the
        `init_dict=` sites of `femm_pyleecan` (Step 14 decision).
- [x] (2026-11-22) Mark the class-independent functions for
      `src/pyleecan/utils/` (Phase 2). Audit of the `Functions_new` modules
      that stay (not the deprecated modules and aliases, the vendored code,
      the rule functions, the hand-written parent readers): a module is
      class-independent when it imports no pyleecan class, at runtime or for
      typing, directly or through the modules it imports.
  - `utils/` candidates (class-independent): `utils.get_path_binary`,
    `utils.init_environment`, `utils.init_fig`, `utils.labels`,
    `utils.make_ndarray_equal`, `utils.path_tools`, `utils.geometry` (all
    but `cut_lines_between_angles`, which takes `Line` lists),
    `Winding.gen_phase_list`; the SciDataTool math helpers
    (`change_referential`, `conversions`, `derivation_integration`,
    `fft_functions`, `filter_spectral_leakage`, `fix_axes_order`,
    `interpolations`, `nudft_functions`, `set_routines`, `sum_convolution`,
    `sum_mean`, `symmetries`) and plots (`SciDataTool.Plot`: `init_fig`,
    `plot_2D`, `plot_3D`, `plot_4D`).
  - Class-independent, but with a Phase 2 home already decided: the file
    backends `Load.load_array` / `load_hdf5` / `load_json` / `load_pkl`,
    `Save.save_array` / `save_hdf5` / `save_pkl` (load and save classes,
    group 12), `pv_plotter_pyleecan` (interface object, like
    `femm_pyleecan` and `gmsh_pyleecan`).
  - Class-dependent, stay with the classes: `SciDataTool.dqh_transformation`
    (`DataTime` / `DataFreq` helpers), `SciDataTool.is_axes_in_order`,
    `omp` (`Data1D`), `parser` (`RequestedAxis`), `utils.geometry.cut_lines_between_angles`,
    `Save.save_json`, `load` / `save`, `Load.retrocompatibility`,
    `Load.import_class` and `Converter.rule_functions` (loaders),
    `gmsh_pyleecan`.

## Step 16: parent links, second pass

Same signature rule as Step 11 (optional container argument, fallback through
`container_or_parent`); each new site is added to
[Phase 2 deprecations](#phase-2-deprecations).

- [x] (2026-11-22) Remove the reads left by Step 11, package by package (Slot, Machine,
      Simulation, Loss, Output, Optimization). Direct `.parent` reads at the
      start (2026-11-22): `Methods_new` 486 in 202 modules (slot 194, machine
      148, simulation 58, output 26, loss 21, electrical 18, structural 11,
      magnetics 5, optimization 4, force 1), `Functions_new` 7 (the three
      hand-written modules).
  - [x] (2026-11-22) Slot package: 194 -> 0. Same rule as Step 11 (`lam:
        Lamination | None = None`, read once with `container_or_parent`).
        The 56 `plot_schematics*` of the slots and holes (`if self.parent
        is None` / `lam = self.parent` / `self.parent.Rext`; the inner
        `plot_schematics` calls pass `lam` on, the default laminations
        included) and the accessors reading the lamination (Hole
        `get_R_id`, `get_Rbo`, `get_Rext`, `get_is_stator`,
        `build_geometry`, `comp_mass_magnets`, `comp_mass_magnet_id`,
        `comp_volume_magnets`; Slot `get_name_lam`, `get_surface_tooth`,
        `comp_width_opening`; `SlotM17.check`, `comp_height`,
        `comp_surface`, `comp_surface_active`), then the Step 11 pass run
        as a tool on the frozen sources (`add_container_arguments` with the
        two specs below, then `add_type_hints`): every override of the
        family takes `lam` (Slot: the plots, `check`, `comp_height`,
        `comp_surface`, `comp_surface_active`, `get_name_lam`,
        `get_surface_tooth`, `comp_width_opening`; Hole family: the plots
        and the accessors above), the laminations pass `self`
        (`self.slot.comp_surface_active(lam=self)`, the holes of
        `LamHole.build_geometry`, `NotchEvenDist`) and the GUI the
        lamination it holds (54 calls: `lam.slot.check(lam=lam)`,
        `self.slot.comp_surface(lam=self.lamination)`). The `from . import *`
        of the modules edited named (the wildcard kept the class generator
        from inlining them: 20 `check`, 3 ventilations). Checks: class tests
        both backends, Slot / Machine method tests 1131 passed and the
        schematics plot tests 157 passed with each backend, GUI tests of the
        machine setup pages 524 passed with each backend; `ty` unchanged.
  - [x] (2026-11-22) Machine package: 148 -> 0, with the Step 11 pass run
        as a tool (specs per family): `Winding` family `lam` (the
        connection matrix, turns, factors, plots, `WindingUD` imports and
        `init_as_*`; `plot_linear` also `machine`, depth 2, for the window
        title), `Conductor` and `EndWinding` families `winding` and `lam`
        (depth 2), `Skew` `lam` and `machine`, `Bore` and `Notch` families
        `lam`, `Frame` family and `Lamination` family (`get_label`, the
        plots, `comp_mmf_unit`) `machine`. The containers known by the
        callers are passed (the laminations to their winding, the winding
        to its conductor and end winding, the machine to its laminations;
        GUI: `SWinding` (`lam=self.obj`, `machine=self.machine`), `SSkew`,
        the bore pages). By hand: the guards the pass wrote with a shorter
        chain (`lam is None and self.parent is None`: the `EndWinding*`,
        `Skew.comp_angle`). Legacy bug found: `self.get_logger.warning(`
        (missing call, AttributeError instead of the warning) in
        `EndWindingCirc` / `EndWindingRect` and `VarLoad.set_OP_array`:
        `get_logger(self).warning(`. Checks: class tests, Slot / Machine
        method and plot tests (4254 passed with each backend; 3
        pre-existing failures of `test_ICEM_2020`, before Step 16 too:
        `OPdq` rejected by an `OP` field, `test_WindingUD_layer`), GUI tests
        of the winding, skew, bore, bar, conductor, notch and preview pages
        49 passed with each backend.
  - [x] (2026-11-22) Simulation package: 58 -> 0, by hand (the shapes are
        not the pass pattern: `isinstance` guards, walks, base calls):
        - the inputs' `gen_input` (`InputVoltage`, `InputCurrent`,
          `InputFlux`, `InputForce`) and `Input.comp_axes` take `simu` and
          `output` (depth 2); the base calls (`InputVoltage.gen_input(self,
          ...)`, `super(type(self), self).gen_input(...)`) pass them on;
          `Simu1.run_single`, `Force` / `Magnetics.comp_axes` and the GUI
          preview table pass them;
        - `Simulation.run(output=None)`: the given output or the parent,
          else a new `Output` / `XOutput`; it passes its simulation and
          results to `var_simu.run`; `comp_LUTdq` and the NSGA2 evaluation
          pass the output they hold;
        - the multi-simulations take `simu` (`VarSimu.run` /
          `check_param`, `VarParamSweep.check_param`, `VarOpti.run` /
          `check` / `get_full_solver`, `VarLoadCurrent` / `VarLoadVoltage`
          `get_input_list`), the `run` methods also `xoutput` (depth 2);
        - new helper `ancestor_with(obj, attribute, container, name)`
          (`classes_common/parents.py`, with `container_or_parent`; tests in
          `Tests/New/test_container_or_parent.py`): the parent walk of an
          unknown depth, for `OP` / `EEC.get_machine_from_parent`,
          `VarLoad.set_OP_array` (`simu`, the simulation holding the input:
          the parent or its parent) and the `get_elec_datakeeper` of the
          VarLoad family (`simu`, given by `gen_datakeeper_list`). Phase 2
          adds its DeprecationWarning with the one of `container_or_parent`.
        Checks: class tests, Simulation method tests (43 passed, 4 skipped)
        and simulation / preview GUI tests pass with each backend; `ty`
        unchanged.
  - [x] (2026-11-22) Output, loss, electrical, structural, magnetics,
        optimization, force packages: 82 -> 0 (no direct parent read left
        in `Methods_new`):
        - the guards Step 11 kept (`if output is None and self.parent is
          None`): one message -> `if output is None:`, two messages (the
          missing level) -> `container_or_parent(self, None, "simu")`; the
          `else: pass` left by the pass removed;
        - the pass as a tool: the sub-outputs take `output` (`OutElec`
          getters and `store`, `OutMag` `comp_emf` / `comp_power` /
          `comp_torque_MT` / `store`, `OutLoss` getters and plot;
          `OutLossModel` `out_loss` and `output`), `Loss.comp_all_losses`
          `output`, `ElecLUTdq` `simu` (and `output`), `get_slice_model` /
          `MagFEMM.build_meshsolution` and `StructElmer.gen_case` `simu`,
          `Mode` `meshsol`; the calls on a local output pass it
          (`output.elec.get_Is(output=output)`, 21 calls, GUI included);
        - by hand: the loss models' `comp_coeff` (Joule `output`, Winding
          `simu`, Proximity `loss` and `simu`; the conductor's slot and
          turns read on the lamination it comes from), `DriveWave.get_wave`
          (`output`, depth 4, instead of `check_parent(self, 4)`),
          `Structural.comp_axes` (`output` optional), `XOutput.plot_pareto`
          (`solver`, the OptiSolver holding it); the parent of another
          object through the helper (`container_or_parent(machine, None,
          "simu")` in `EEC.comp_fluxlinkage`, the magnet's hole / lamination
          in `MagElmer.solve_FEA`, the problem simulation's output in the
          optimization solvers).
        Checks: class tests; Methods, Plot, Simulation and Functions tests
        4735 passed with each backend; loss validation tests 14 passed
        with each backend; simulation / preview GUI tests pass; `ty`
        unchanged. Failures before Step 16 too (checked on the commit
        before the step): `test_ICEM_2020` (3), `test_post_var_simu`, the
        retrocompatibility `test_save_OPM_retro` / `test_load_opti`, the
        multi-simulation validations (`VarSimu` parent type,
        `XOutput._get_symbol_data_` arguments), the collection of
        `test_save_load` / `test_import_class` (`InitUnKnowClassError`).
        Found: `Loss.run` passes `meshsol=` to `comp_axes`, which
        `LossFEA.comp_axes` does not take (LossFEA overrides `run`).
- [x] (2026-11-22) Function helpers with explicit arguments: `check_parent`,
      `assign_femm_surface`. `femm_pyleecan.assign_FEMM_surface` (and
      `MagElmer.solve_FEA`) read the hole or lamination of a magnet from its
      label (`machine.get_lam_by_label(...)`, `get_hole_list()[R_id]`, as
      `get_obj_from_label`) instead of `mag_obj.parent` / `hole.parent`;
      `check_parent` (no caller left, `DriveWave.get_wave` reads its output
      with `container_or_parent`) is a deprecated alias on
      `container_or_parent` (it warns; Phase 2 register); the deprecated
      `Functions_new/get_logger.py` walks with `container_or_parent`.
- [x] (2026-11-28) Tests of a refactored package hand-maintained; numerical parity against
      legacy, from the Step 12 baseline.
  - [x] (2026-11-22) Parity after the Step 16 packages, `Tests/New/Methods`
        per package (both backends the same): Converter 49, Frame 5,
        Geometry 282, Import 28, Machine 79, Mesh 42 (6 skipped),
        Simulation 43 (4 skipped), Slot 1052 passed: as the baseline or
        better (Frame and Simulation failures of the baseline fixed by Steps
        13 and 16). The legacy-derived tests still call the methods without
        the containers (the fallback), so they measure the parity.
  - [x] (2026-11-22) `Tests/New` frozen (decided by the maintainer,
        2026-11-22): `TESTS_NEW_FROZEN` in `generate_test_new_classes.py`,
        the full generation copies nothing (`generate_tests(frozen=False)`
        for the generator unit tests); a change of a legacy test is ported
        by hand. The generator unit tests fixed on the way (stale
        expectations: the backend aliases, the `TEST_FIXES` check on the
        temporary trees).
  - [x] (2026-11-22) `ContainerFallbackWarning` (`PendingDeprecationWarning`)
        emitted by `container_or_parent` / `ancestor_with` when a parent
        link gives the container (stacklevel: the caller of the method).
        First count, `Tests/New` Classes / Methods / Plot / Functions /
        Simulation / GUI on dataclass (5388 passed, the 6 known failures):
        the fallback is used at 281 lines of 86 test modules, and inside
        the library at 608 call sites of `Classes_new` (the `Methods_new`
        calls not passing the container they hold), 11 of `Functions_new`
        (FEMM, GMSH) and 10 of `GUI_new`.
  - [x] (2026-11-22) The tests pass the containers: 268 calls rewritten by
        a tool from the recorded call sites (the receiver chain gives the
        container: `test_obj.slot.get_Rbo(lam=test_obj)`,
        `machine.rotor.plot(machine=machine)`, depth 2:
        `end_winding.comp_inductance(lam=..., winding=...)`), 13 by hand
        (ventilation fixtures giving the lamination, `gen_input(simu=...,
        output=...)`, `set_OP_array(..., simu=simu)`, `simu.run(output=out)`).
        `Tests/New/conftest.py` turns the warning into an error when the
        caller is a `Tests.New` module (`CONTAINER_FALLBACK_FILTER`, filter
        on the module of the warning: the fallbacks inside the library are
        not concerned); test `Tests/New/test_container_fallback_filter.py`.
  - [x] (2026-11-22) The library calls that hold the container pass it
        (from the recorded sites, mapped back to `Methods_new`): 206 calls
        in 114 modules (`self.get_Rbo(lam=lam)`, `self.is_outwards(lam=lam)`
        in the slot methods, `get_label(machine=machine)`,
        `get_loss_scalar(..., output=output)`); `femm_pyleecan` (labels:
        `get_label(machine=...)`, `get_sliding_band(..., machine=None)`);
        `gmsh_pyleecan` through `FUNCTION_LEGACY_FIXES`, now applied to the
        legacy modules of the interface objects too (`femm_modules`); the
        GUI pages pass their machine to the lamination plots and mmf, and
        `SSkew` its lamination and machine to `comp_angle`.
        Not by this pass: the calls inside a notch slot (`lam` is the
        Notch: `lam.get_Rbo()` needs the notch's lamination).
        Found on the way: `draw_FEMM` draws the laminations of an edited
        copy of the machine (`machine_edit`) but gave the original machine
        to `draw_FEMM_lamination`; the legacy label read the copy through
        the parent: new `lam_machine` argument. `test_ICEM_2020` and
        `test_lamination_label` still imported the legacy classes
        (`pyleecan.Classes.import_all`): backend imports, which fixes the 3
        `test_ICEM_2020` failures known before Step 16.
        Checks: `Tests/New` Classes / Methods / Plot / Functions /
        Simulation / GUI, 5391 passed with each backend, the known failures
        only (`test_save_OPM_retro`, `test_load_opti`, `test_post_var_simu`).
  - [x] (2026-11-22) The helpers without the container argument that call
        the container methods on `self` (slot `_comp_point_coordinate`,
        `_comp_line_dict`, `comp_surface_opening`, `comp_angle_opening`,
        `comp_radius`, `get_H1`, ...: 23 methods in 137 modules, fixed point
        of the calls) get a pass-through `lam` argument (no read of their
        own): the Step 11 pass (`add_container_arguments`, then
        `add_type_hints`) run as a tool with one spec, the Slot family and
        every method of it taking `lam`; the laminations pass `lam=self`
        (401 modules). Fallback warnings of the `Tests/New` run: about 81000
        -> 7400, none left at a test or GUI call.
  - [x] (2026-11-22) The same tool on the other families: pass-through
        `lam` for the Hole (73 modules), Winding, Bore and Notch helpers,
        `machine` for the Lamination ones (`build_geometry`,
        `build_yoke_side_line`, `comp_angle_d_axis`, `comp_mmf_dir`, ...),
        the callers holding them pass them; the edited `check` modules
        import their errors by name (`from . import *` kept the class
        generator from collecting them: `S50_NoneError` missing from
        `errors.py`). The origin of each remaining fallback recorded (the
        first frame up the stack that does not hold the container as a
        None local): 509 more test calls given their container by the tool
        (`Slot.comp_height(test_obj.slot, lam=test_obj)` included), 11 by
        hand (`test_SlotUD` no longer sets `slot_2.parent`).
  - [x] (2026-11-22) Static pass over `Tests/New` (the `Validation` and
        `Tutorials` trees are not run in the usual scope): `X.slot/hole/
        winding/bore.m()` -> `lam=X`, `X.stator/rotor.m()` -> `machine=X`,
        `X.loss/elec/mag.m()` -> `output=X` (151 calls), `X.simu.<model>.
        run()` -> `output=X`, `simu.run()` after `out = Output(simu=simu)`
        -> `output=out` (6 modules). The `Validation` / `Tutorials` tests
        not run since may still hold a fallback, now an error: fix them
        when they run.
  - [x] (2026-11-28) The machine down to the slot geometry: option (b)
        (decided by the maintainer), the lamination passes its label. The
        slot and hole labels read `lam.get_label()`, which needs the
        machine (the index of the lamination: `Stator-0`). Options were
        (a) a `machine` argument through the slot geometry, (b) a
        `lam_label` argument, (c) the label stored on the lamination.
        - the surface builders (`build_geometry` of the Hole family and
          the ventilations, `build_geometry_active`, `get_surface_active`,
          `get_surface_opening`, `get_surface_wedge`, `get_surface_wedges`,
          `get_surface_tooth`, `plot_active`, `Hole.plot`,
          `convert_to_SlotUD2`, `Hole.convert_to_UD`, `get_name_lam`) take
          `lam_label: str | None = None` (default `lam.get_label()`, read
          only when needed) and pass it on: a tool on the frozen sources
          (148 + 17 modules of `Methods_new/slot`, every override of the
          family);
        - the computations that only need numbers (`Slot.comp_height_active`,
          `comp_surface_active`, `comp_surface_opening`,
          `comp_surface_wedges`, `Hole.comp_surface`, `comp_radius`) and the
          `plot_schematics*` give the lamination type,
          `lam.get_label(is_add_id=False)`: `Lamination.get_label` looks for
          the machine only for the index now, `Notch.get_label` passes
          `is_add_id` on (it was dropped);
        - the laminations pass `lam_label=self.get_label(machine=machine)`
          (or the label they already computed), `NotchEvenDist.
          build_geometry_key` takes `lam_label` too;
        - calls that dropped their container, found by counting the
          fallbacks: `Machine.build_geometry` / `plot_anim_rotor` / `plot`
          (also the compared machine) pass `machine=self`; the base
          `build_geometry` calls of the laminations (`LamSlot`,
          `Lamination`, `LamSlotWind`, `LamSquirrelCage`) and
          `get_surfaces_closing` pass `machine`; `Lamination.build_geometry`
          passes `lam` to the ventilations and notch keys,
          `LamSquirrelCageMag` / `LamSlotMultiWind` / `LamSlotMulti` to
          their holes and slots; `LamH` surfaces, volumes, masses and yoke
          radii pass `lam` to the holes; `Lamination.comp_surfaces` and
          `build_radius_lines` to the bore and yoke; `Machine.comp_masses`
          its machine to the lamination labels.
        Parent fallbacks of `build_geometry`, `plot`, `comp_masses` and the
        lamination geometry of 6 machines of `Data/Machine` (Toyota_Prius,
        SCIM_006, SPMSM_003, Benchmark, SynRM_001, LSRPM_001): 206 -> 1
        (`BoreLSRPM` surface, fixed after the count). Test:
        `Tests/New/test_lam_label.py`. `ty` unchanged (slot 1, machine 10).
        Found: `LSRPM_001.comp_masses()` failed, also in legacy
        (`HoleMLSRPM` has no `comp_surface_magnet_id`, called by
        `HoleMag.comp_surface_magnets`): fixed 2026-11-28, the method
        written in `Methods_new/slot/HoleMLSRPM` (`comp_surface_magnet`
        for its only magnet) and listed in the new
        `moved_functions.HAND_WRITTEN_METHODS` ({class: methods} added by
        hand to the frozen `Methods_new`, missing from the CSV method
        lists; three legacy modules are not methods either, so the class
        folders cannot give the lists). Test:
        `Tests/New/test_hand_written_methods.py`.
  - [x] (2026-11-28) The slot of a notch (`NotchEvenDist.notch_shape`):
        its container was the Notch, whose `get_Rbo` / `get_Ryoke` /
        `is_outwards` / `get_label` need the notch's lamination (fallback to
        the notch's parent). Settled without the two options considered (a
        lamination-like view, a `lam_of_notch` argument): these Notch methods
        only forward to the lamination (legacy: "to make
        lam.notch[ii].notch_shape match lam.slot parent"), so the notch gives
        its lamination to its shape as the container, as the notch page of
        the GUI already does (`lam_notch.slot = notch_shape`). The
        `NotchEvenDist` methods resolve their lamination once
        (`build_geometry_key`, `get_notch_desc_list` and `comp_surface`, the
        last two given a `lam` argument) and pass it to the shape; the
        laminations pass themselves (`build_radius_desc`, `comp_surfaces`,
        `get_notches_surf`, `LamSlot.comp_radius_mec`), `femm_pyleecan`
        the lamination it draws (key mesh, `get_key_Ox_radius`). The Notch
        forwards stay for the legacy fallback (the parent of a notch shape
        is the notch), the hints keep `Lamination | Notch`. Found on the
        way: `Lamination.comp_surface_axial_vent` did not pass the
        lamination to the ventilations. Parent fallbacks of
        `build_geometry`, `comp_masses` and the plots of Tesla_model_3 and
        SPMSM_LamSlotMultiWind: 0. Test: `Tests/New/test_notch_container.py`
        (same surfaces and lines as with the notch as container).
- [x] (2026-11-22) No parent read left in `Methods_new` and `Functions_new`
      outside `container_or_parent` (and `ancestor_with`, its walk of an
      unknown depth); the parent links stay only in the legacy layer.
      Direct `.parent` reads: `Methods_new` 486 -> 0, `Functions_new` 7 ->
      0 (AST count of the `.parent` attributes).
- [x] (2026-11-22) The `GUI_new` calls of each refactored package updated in the same
      increment (slot 54 calls, machine: winding, skew and bore pages,
      simulation: preview table, outputs: simulation page).
- [x] (2026-11-22) `Winding.find_wind_phase_color` as a regular method reading
      the connection matrix (like `get_phase_id`): `find_wind_phase_color(
      self, label, wind_mat=None)` (default `self.get_connection_mat()`),
      the legacy body static as `_find_wind_phase_color(label, wind_mat)`
      (the deprecated alias at the old path calls it; spec `bound` in
      `moved_functions.py`, the methods by hand). `LamSlotWind.plot` and
      `LamSlotMultiWind.plot` call it on the winding when they have its
      matrix, and keep the first phase color otherwise (no winding,
      `WindingSC`: `_find_wind_phase_color(label, None)`). Checks: Machine
      method and plot tests, winding GUI tests with each backend.

## Step 17: GUI, second pass

- [x] (2026-11-22) Direct parent reads of the dialogs: none left in
      `GUI_new` (the `self.parent` left are Qt widget parents).
      - the hole pages (`PHole*`) take `lam` and `machine` (given by
        `WHoleMag`), their hole calls pass `lam=self.lam`; `PHoleM51` tests
        `isinstance(self.machine, MachineIPMSM)` (no machine given: kept as
        a magnet hole; the legacy page failed on `None.parent`);
        `PHoleMUD` copies `self.lam` for its plot, gives it to the DXF
        dialog, and sets the reloaded hole again in its lamination instead
        of saving / restoring `hole.parent`;
      - `WMatSelect` / `WMatSelectV.update(..., machine=None)` instead of
        the parent walk up to the machine (the material library dialog
        edits the machine materials): the 57 calls of the pages pass
        `machine=self.machine`; `PCondType11/12` (from `SWindCond`),
        `WSlotMag` (from `SMSlot`), the `PMSlot*` pages and
        `WWSlotMag.update` take the machine;
      - tests: the hole page tests give `lam` (and `machine` for
        `PHoleM51`).
- [x] (2026-11-22) Parent wiring the dialogs rely on: the GUI calls pass
      the containers the pages hold (tool on the receivers:
      `lam.slot.comp_angle_opening(lam=lam)`, `self.slot...(lam=
      self.lamination)`, the lamination plots and mmf `machine=
      self.machine`). The fallbacks left come from the slot geometry
      labels (Step 16, to decide).
- [ ] Input validation on the target model: the dialog edits a working copy,
      validation by the model (validated assignment or `model_validate` of the
      edited dump), errors reported per field; widget limits from `ClassInfo`
      only; the `check()` errors kept for the geometric consistency.
- [ ] GUI tests hand-maintained, with each backend; machines built with the
      GUI give the same dump as with the legacy GUI.
      First check (2026-11-28, Step 18 `--gui`): the Toyota_Prius edited
      in each GUI saves the same file (pydantic: integers of float fields
      saved as floats).
- [ ] The `-1` / `None` conventions left in the GUI removed with the legacy
      layer (Phase 2).

## Step 18: backend comparison (benchmark)

Same scenarios on each backend (`--backend=dataclass|pydantic`, `GUI_new` /
`GUI_pydantic`), with the legacy classes as a reference where they apply.
First figures: creation time in Step 2 of the plan (`Segment`, `LamSlotWind`).

- [x] (2026-11-22) Micro benchmarks: `Tests/New/Benchmark/benchmark_backends.py`
      (not collected by pytest; `MPLBACKEND=Agg uv run python -m
      Tests.New.Benchmark.benchmark_backends`), one subprocess per
      backend, legacy as reference. First run (2026-11-22, Windows, median
      of 5, us per call unless stated; the `load` times are a first load,
      class imports included):

      | Scenario [us] | legacy | dataclass | pydantic |
      |---|---:|---:|---:|
      | import [ms] | 1664 | 1568 | 1824 |
      | `Segment()` | 1.4 | 2.8 | 25.1 |
      | `LamSlotWind()` | 113 | 203 | 1026 |
      | valid assignment | 0.4 | 0.5 | 11.4 |
      | invalid assignment | 1.0 | 1.1 | 12.0 |
      | load Toyota_Prius [ms] | 29.3 | 33.0 | 46.5 |
      | load SCIM_006 [ms] | 8.6 | 13.9 | 34.6 |
      | dump Prius (`as_dict` / `model_dump`) | 44 | 118 | 155 |
      | validate Prius (`init_dict` / `model_validate`) | 259 | 7700 | 4793 |
      | copy Prius (`copy` / `model_copy(deep=True)`) | 284 | 668 | 2711 |
      | `==` Prius | 32 | 169 | 160 |
      | `slot.comp_surface()` (parent fallback) | 1.5 | 7.1 | 11.2 |

      Findings: the pydantic `model_dump` of a loaded machine failed
      (`Material.mag` None: the wrap serializer got None back): fixed in
      `PyleecanModel._dump_class`, test in `Tests/New/Cross`; the
      dataclass `model_validate` of a machine is 30 times slower than the
      legacy `init_dict`: half of it was `typing.get_type_hints` recomputed
      for every object, now cached per class (`class_hints`,
      `_pyleecan_class.py`): 7.7 -> 3.7 ms, the rest spread over the field
      deserialization (dacite, `_walk_types`); pydantic pays its validation
      on creation and assignment (20 to 25 times the dataclass time); the
      parent fallback costs about 5.5 us per call on the new backends (the
      `ContainerFallbackWarning`: `warnings.warn` walks the stack; with
      `lam=lam` the dataclass `comp_surface` is 1.4 us, as legacy). Report
      and Phase 2 decision when the other benchmark items are done.
- [x] (2026-11-22) Machine files: load and save of the 37 files of
      `Data/Machine`, memory (`--files` mode of the same script, class
      imports out of the timing; peak memory of the loaded machines with
      `tracemalloc`). All 37 load and save with each backend:

      | Machine files | legacy | dataclass | pydantic |
      |---|---:|---:|---:|
      | load 37 files [ms] | 412 | 1055 | 1815 |
      | save [ms] | 78 | 214 | 97 |
      | loaded machines, peak [MB] | 6.6 | 4.3 | 9.6 |

      The dataclass objects take the least memory; the pydantic save is
      close to legacy (serializer in Rust), its load is the slowest
      (validation of every field).
- [x] (2026-11-28) Methods and simulations: `--methods` mode of the same
      script (median of 3, ms per call, one process per backend; the new
      backends pass the containers, legacy reads its parents; the
      simulations are electrical with an equivalent circuit, no FEMM):

      | Method / simulation [ms] | legacy | dataclass | pydantic |
      |---|---:|---:|---:|
      | Toyota_Prius build_geometry | 6.34 | 12.6 | 94.1 |
      | Toyota_Prius comp_masses | 6.11 | 7.93 | 14.3 |
      | Toyota_Prius comp_periodicity_spatial | 0.017 | 0.010 | 0.067 |
      | Toyota_Prius winding matrix | 6.71 | 6.93 | 6.90 |
      | Toyota_Prius comp_mmf_unit | 1.30 | 1.50 | 2.62 |
      | SCIM_006 build_geometry | 5.51 | 10.9 | 80.3 |
      | SCIM_006 comp_masses | 0.050 | 0.047 | 0.055 |
      | SCIM_006 winding matrix | 4.15 | 4.65 | 4.73 |
      | SCIM_006 comp_mmf_unit | 0.86 | 1.02 | 2.31 |
      | simulation elec (EEC) | 5.58 | 6.87 | 20.8 |
      | simulation elec (EEC, PWM) | 21.5 | 23.2 | 57.5 |

      Parity suites of the freeze (`Tests/New/Methods/<package>`, pytest
      time, s, dataclass / pydantic): Converter 3.2 / 3.7, Frame 3.1 / 3.4,
      Geometry 1.2 / 1.4, Import 12.5 / 12.6, Machine 5.9 / 7.0, Mesh 3.5 /
      3.9, Simulation 8.8 / 9.8, Slot 6.5 / 8.5 (the legacy suites are not
      run, usual scope).

      Findings:
      - the numerical methods (winding matrix, mmf, periodicity) cost the
        same on the three backends: numpy dominates;
      - the methods building objects pay the creation cost: `build_geometry`
        (thousands of `Segment` / `Arc` / `SurfLine`) is 2 times legacy with
        dataclass, 15 times with pydantic (26 us per `Segment`); the
        profile of the pydantic `build_geometry`: half of it in the legacy
        layer (`LegacyModel._store_with_parent`, the parent links set on
        every assignment, with `inspect` lookups), which Phase 2 removes;
      - simulations: dataclass +5 to +25 %, pydantic 2.7 to 3.7 times
        legacy (object creation in the outputs and the SciDataTool data);
      - bug found: the electrical simulation with PWM failed on both new
        backends (`DataDual.n2dqh` in `OutElec.get_electrical`, fixed);
      - every backend loaded PySide6 with any machine (the `Winding` class
        imported the vendored swat_em plots); shiboken's import hook then
        ran on each import statement executed (75 000 calls in 3
        `build_geometry`). The plots are imported by `Winding.plot_radial`
        only ("lazy import" comment, kept local by the class generator).
- [x] (2026-11-28) GUI scenarios: `--gui` mode of the same script, one
      process per GUI (legacy `GUI`, `GUI_new`, `GUI_pydantic`, Qt
      offscreen, file dialogs and message boxes patched): `DMachineSetup`
      opened, Toyota_Prius loaded, the 11 pages visited, stator `Rint` and
      slot `H0` typed in mm (`QTest.keyClicks` + `editingFinished`), an
      invalid `H0`, save, the saved file loaded back and compared. Third run
      (the first imports compile the modules):

      | GUI scenario | legacy | dataclass | pydantic |
      |---|---:|---:|---:|
      | import GUI [ms] | 5140 | 4080 | 5660 |
      | open DMachineSetup [ms] | 21 | 62 | 60 |
      | load machine [ms] | 70 | 83 | 101 |
      | visit 11 pages [ms] | 697 | 694 | 956 |
      | slowest page (Stator Winding) [ms] | 271 | 271 | 361 |
      | edit stator Rint [ms] | 0.30 | 0.18 | 0.31 |
      | edit slot H0 [ms] | 0.16 | 0.14 | 0.32 |
      | save [ms] | 7.4 | 31 | 16 |
      | saved file (sha1 of the JSON) | 1a8248c019 | 1a8248c019 | 15f724dd98 |
      | same, numbers as float | 294e4ca094 | 294e4ca094 | 294e4ca094 |

      Findings:
      - the three GUIs give the same machine: the edited values are saved,
        and the saved files are identical for legacy and dataclass; the
        pydantic file differs only by the integers given to `float` fields,
        saved as floats (`Wrvd: 0` -> `0.0`, `epsr: 1` -> `1.0`: pydantic
        coerces them, lax mode), same values once loaded;
      - invalid values: the class validation is not reached from the setup
        pages. The `FloatEdit` fields clamp to the bounds of the field
        (`Gen_*` modules, `validator().setBottom(0)` from `ClassInfo`): `-1`
        typed drops the `-`, `-1` set as text gives `H0 = 0` on `value()`,
        no error reported, the same with each GUI. Behind the GUI, an
        invalid assignment (`slot.H0 = -0.001`) raises `CheckMinError` with
        each backend and keeps the old value. The per-field error reporting
        is Step 17 (input validation on the target model);
      - times: the page and edit costs are close (the widgets and the
        output computations dominate), pydantic 1.4 times legacy on the
        page visits (`Stator Winding`: the winding matrix and plot); the
        new backends open `DMachineSetup` 3 times slower (the material
        library load, 40 ms); the save is the machine-file figure above
        (dataclass dump). No GUI time is a blocker for either backend.
- [x] (2026-11-28) Report drafted (below, "Step 18 report").
- [x] Decision for Phase 2 (user, 2026-11-28): the recommendation is
      accepted (pydantic; parent links removed first, benchmark rerun,
      dataclass deleted if the acceptance figures are met, else the
      geometry bulk creation sped up first). Phase 2 work on the branch
      `release_v2`.

### Step 18 report (2026-11-28, recommendation accepted)

**Question.** Phase 1 built two implementations of the same classes from one
generator and one method source: `Classes_new` (stdlib dataclasses, dacite
for loading, hand-written validation in `_validation.py`) and
`Classes_pydantic` (pydantic v2 models, the reference target of the plan).
Phase 2 removes the legacy code. Which backend does it keep?

**Method.** `Tests/New/Benchmark/benchmark_backends.py`, one process per
backend, legacy classes as the reference, Windows, CPython 3.14. Four modes:
micro benchmarks (default), machine files (`--files`), methods and
simulations without FEMM (`--methods`), scripted GUI setup (`--gui`).
Correctness: the hand-maintained `Tests/New` suites with each backend.

**Measurement note.** The figures recorded earlier in this step
(2026-11-22 tables, the first `--methods` table) are inflated by PySide6:
the `Winding` class imported the swat_em plots (fixed 2026-11-28, lazy
import), and the benchmark workers were started with `-m Tests.New...`,
whose `Tests/__init__.py` imports PySide6 (fixed: workers started from the
file path). Shiboken's import hook then slows down every import statement
run by the timed code, and the pydantic legacy layer runs some on every
object creation and assignment (`_store_with_parent`,
`_assert_parent_type`): pydantic `Segment()` 26 us with PySide6 loaded, 13
us without. The figures below are the reruns without PySide6. A GUI user
still pays the hook (PySide6 is loaded): the function-level imports of the
legacy layer go away with it in Phase 2.

#### Results (2026-11-28 rerun)

Times as a ratio to legacy (legacy = 1, its time in parentheses; the
GUI rows from the `--gui` table above, PySide6 loaded):

| Scenario | legacy | dataclass | pydantic |
|---|---:|---:|---:|
| `Segment()` (1.5 us) | 1 | 1.9 | 8.6 |
| `LamSlotWind()` (125 us) | 1 | 1.7 | 5.0 |
| valid assignment (0.4 us) | 1 | 1.3 | 23 |
| load 37 machine files (575 ms) | 1 | 1.6 | 2.6 |
| save 37 machine files (93 ms) | 1 | 1.3 | 1.1 |
| `model_validate` Prius (0.27 ms, `init_dict`) | 1 | 14 | 11 |
| `model_copy(deep=True)` Prius (0.32 ms) | 1 | 2.4 | 5.0 |
| `==` Prius (31 us) | 1 | 5.5 | 5.4 |
| `build_geometry` Prius (6.8 ms) | 1 | 1.8 | 8.3 |
| winding matrix, `comp_mmf_unit` | 1 | 0.9 to 1.1 | 1.0 to 1.6 |
| electrical simulation, EEC (5.4 ms) | 1 | 1.2 | 2.5 |
| electrical simulation, EEC + PWM (21 ms) | 1 | 1.0 | 1.8 |
| GUI: visit the 11 setup pages (0.7 s) | 1 | 1.0 | 1.4 |
| GUI: edit a field, save | ms or less with each backend | | |

Memory of the 37 loaded machines (`tracemalloc` peak): legacy 7.0 MB,
dataclass 4.1 MB, pydantic 9.7 MB.

**Phase 2 estimate.** The same scenarios with the parent-link part of the
legacy layer switched off at runtime (`__setattr__`, `__init__`,
post-init hooks patched to the target base; the pydantic wrap validator of
every field and the lenient dataclass checks still run: a conservative
estimate):

| Scenario | dataclass now | dataclass Phase 2 | pydantic now | pydantic Phase 2 |
|---|---:|---:|---:|---:|
| `Segment()` [us] | 2.8 | 1.8 | 13.1 | 4.3 |
| `LamSlotWind()` [us] | 224 | 94 | 576 | 57 |
| valid assignment [us] | 0.54 | 0.37 | 9.1 | 3.0 |
| load Toyota_Prius, warm [ms] | 6.8 | 5.7 | 4.3 | 2.5 |
| `build_geometry` Prius [ms] | 11.8 | 7.9 | 54.6 | 18.6 |
| load 37 machine files [ms] | 913 | 852 | 1519 | 1119 |

The simulations cannot run with the parent links off: `OPdq.get_felec` /
`get_N0` (and `OPslip`) find the machine with `get_machine_from_parent`
(13 callers, in the Phase 2 deprecation register): no estimate for them
until that read is replaced by an argument.

Two thirds of the pydantic cost is the legacy layer (parent links set on
every assignment, wrapped lists, function-level imports), not pydantic:
without it pydantic builds the composite objects (`LamSlotWind`, a loaded
machine) faster than the dataclass backend, whose validation and default
construction run in Python. Pydantic stays 2.5 times slower on the small
objects created in bulk (`Segment`: 4.3 vs 1.8 us), which is what
`build_geometry` creates (about 2.7 times legacy expected; the 37 files
about 1.9 times legacy, dataclass 1.5). `model_construct`
does not help today (10 us for a `Segment`: the legacy post-init still runs);
to be measured again in Phase 2.

#### Behaviour

- Same results: the parity suites of the freeze, the method and plot tests,
  the GUI tests pass with each backend (same known failures); the 37 machine
  files load and save with each backend; a machine edited in each GUI saves
  the same values.
- Same errors: the class checks raise the legacy errors with each backend
  (`CheckMinError`, `CheckTypeError`..., `legacy_check_error` maps the
  pydantic `ValidationError`), the old value kept on a rejected assignment.
- Differences found:
  - pydantic converts the numbers to the type of the field: an integer
    (or a numpy scalar) given to a `float` field is stored and saved as a
    float (`epsr: 1` -> `1.0`); same values, other file bytes. Both new
    backends already convert an integral float in an `int` field
    (`Zs=36.0` -> `36`, legacy keeps `36.0`). Checked 2026-11-28 on
    `LamSlotWind.Rint` / `SlotW11.Zs`: strings and booleans are refused by
    the three backends (`CheckTypeError`), `36.5` in an `int` field too;
    legacy raises an `AssertionError` for a `np.int64` in a `float` field,
    dataclass keeps it as `np.int64`, pydantic stores `1.0`. `strict`
    would refuse the integers instead;
  - pydantic `model_dump` failed on a `None` sub-object (fixed in
    `PyleecanModel._dump_class`, Step 18 micro benchmarks);
  - both new backends: the PWM electrical simulation failed (`n2dqh` of the
    frequency data, fixed), and they are equal to each other everywhere
    else.
- GUI: the setup fields clamp to the class bounds before the assignment, so
  the class validation is not reached from the pages; per-field error
  reporting (Step 17 input validation) works the same on both: it needs the
  error per field, which pydantic gives natively (`ValidationError.errors()`
  with the location), the dataclass backend through `_validation.py`.

#### Maintenance

- dataclass: the validation (`_validation.py`, type / min / max, nested
  containers), the load (dacite plus `_walk_types`), the type-hint cache
  (`class_hints`) and the custom setters are project code, written for this
  migration and maintained with it;
- pydantic: validation, serialization (Rust core: the save is as fast as
  legacy), JSON schema, field metadata and error locations are library
  features with a large user base; the project code is the legacy layer
  (removed in Phase 2) and the class lookup for the polymorphic fields
  (`_load_class` / `_dump_class`);
- keeping both doubles the generated packages (`Classes_*`,
  `Functions_pydantic`, `GUI_pydantic`), the test runs (`--backend`) and the
  places where the two differ (coercion, error mapping).

#### Recommendation

Confirm pydantic as the reference backend and drop the dataclass backend
at the start of Phase 2, after one check:

1. Remove the legacy layer from the pydantic classes first (Phase 2 plan),
   and the parent read of the operating points (`get_machine_from_parent`),
   then rerun this benchmark. Acceptance: `build_geometry` at most 3 times
   legacy, the 37 files loaded at most 2 times legacy (the estimate above
   gives about 2.7 and 1.9), electrical simulations at most 1.5 times legacy
   (not estimated: 2.5 and 1.8 today, with the layer).
2. If met, delete `Classes_new`, `Functions_new`, `GUI_new` (renamed to
   their pydantic counterparts, or the pydantic packages renamed to the
   final names of the Phase 2 layout), `_validation.py`, dacite, and the
   `--backend` option.
3. If the geometry figure is missed, optimize the bulk creation before
   reconsidering the backend: the geometry objects built by the methods
   from validated values can skip the validation (`model_construct`), and
   the `Segment` / `Arc` validators can be narrowed.

Why not dataclass: it is the fastest today (1 to 2 times legacy) and the
lightest in memory, but its advantage is mostly the cost of the legacy
layer, which Phase 2 removes from both; what stays is validation and
loading code the project maintains itself, and a smaller margin on the
small objects only (`Segment`). Why not keep both: no scenario needs both,
and each change of the class generator, the methods or the GUI is then
written and tested twice.

Open points at the time of the decision: strict mode (refuse integers in `float`
fields, or keep the lax coercion: recommended, the files of the users hold
both); the memory (pydantic 2.4 times dataclass, 10 MB for the 37 machines:
not a constraint for machines, to be checked on large outputs with mesh
solutions).

## Phase 2 deprecations

**Superseded (2026-11-29): no deprecation period in v2.** Everything listed
here is deleted in Phase 2, and the container arguments become required; the
register stays as a source of the migration map.

Register of what Phase 1 keeps for compatibility and Phase 2 must deprecate
or remove. Every Phase 1 step adding such a compatibility path adds its sites
here.

Parent fallbacks (Steps 11 and 16): in Phase 2, `container_or_parent` raises a
`DeprecationWarning` when the container is not given; a later release removes
the fallback, the parent links, and makes the argument required.

| Method | Container argument | Added in |
|---|---|---|
| `comp_height_active` of the Slot family (36 classes) | `lam` | Step 11, pass 1 |
| `get_surface_active` of the Slot family (38 classes) | `lam` | Step 11, pass 1 |
| `get_surface_opening` of the Slot family (24 classes) | `lam` | Step 11, pass 1 |
| `Slot.get_surface_wedges` | `lam` | Step 11, pass 1 |
| `Slot.get_Rbo`, `Slot.get_is_stator`, `Slot.is_outwards` | `lam` | Step 11, pass 5 |
| `build_geometry`, `build_geometry_active`, `get_surface_wedge` of the Slot family | `lam` | Step 11, pass 6 |
| `run` of `Electrical`, `ElecLUTdq`, `Magnetics`, `Force`, `Structural`, `StructElmer`, `Loss`, `LossFEA` | `output` | Step 11, pass 2 |
| `Simu1.run_single` | `output` | Step 11, pass 3 |
| `comp_loss`, `comp_loss_freq`, `comp_loss_time`, `comp_loss_value` of the LossModel family | `loss`, `output` | Step 11, pass 4 |
| `plot_schematics` (and `_constant_tooth`, `_top_flat`, `_radial`), `check`, `comp_height`, `comp_surface`, `comp_surface_active`, `get_name_lam`, `get_surface_tooth`, `comp_width_opening` of the Slot family | `lam` | Step 16 |
| `plot_schematics` (and variants), `get_R_id`, `get_Rbo`, `get_Rext`, `get_is_stator`, `build_geometry`, `comp_mass_magnets`, `comp_mass_magnet_id`, `comp_volume_magnets` of the Hole family | `lam` | Step 16 |
| `comp_Ncspc`, `comp_Ntsp`, `comp_connection_mat`, `comp_phasor_angle`, `comp_winding_factor`, `plot_linear`, `plot_radial`, `comp_periodicity`, `import_from_csv`, `init_as_*` of the Winding family | `lam` (`plot_linear`: also `machine`) | Step 16 |
| `comp_skin_effect_inductance`, `comp_skin_effect_resistance`, `comp_width_wire`, `comp_height_wire` of the Conductor family; `comp_length`, `comp_inductance` of the EndWinding family | `winding`, `lam` | Step 16 |
| `Skew.comp_angle`, `Skew.plot` | `lam`, `machine` | Step 16 |
| `plot_schematics`, `get_bore_line`, `get_pole_shape`, `is_yoke` of the Bore family; `get_Rbo`, `get_Ryoke`, `get_label`, `is_outwards` of the Notch family | `lam` | Step 16 |
| `comp_height_gap`, `build_geometry_bar` of the Frame family; `get_label`, `plot`, `plot_winding`, `plot_mmf_unit`, `comp_mmf_unit` of the Lamination family | `machine` | Step 16 |
| `gen_input` of the Input family, `Input.comp_axes` | `simu`, `output` | Step 16 |
| `Simulation.run` | `output` | Step 16 |
| `VarSimu.run`, `VarOpti.run` | `simu`, `xoutput` | Step 16 |
| `check_param`, `get_input_list`, `get_elec_datakeeper`, `VarLoad.set_OP_array` of the VarSimu family; `VarOpti.check`, `VarOpti.get_full_solver` | `simu` | Step 16 |
| `OP.get_machine_from_parent`, `EEC.get_machine_from_parent` (no argument: the lookup itself) | `ancestor_with` walk | Step 16 |
| `OutElec` (`get_electrical`, `get_Is`, `get_Us`, `get_Jrms`, `store`), `OutMag` (`comp_emf`, `comp_power`, `comp_torque_MT`, `store`), `OutLoss` (`get_loss_density_ag`, `get_meshsolution`, `get_power_dict`, `plot_losses`), `Loss.comp_all_losses`, `Structural.comp_axes`, `DriveWave.get_wave` | `output` | Step 16 |
| `OutLossModel.get_loss_scalar`, `get_mesh_solution` | `out_loss`, `output` | Step 16 |
| `ElecLUTdq.comp_LUTdq`, `solve_MTPA`, `solve_power`; `Magnetics.get_slice_model`, `MagFEMM.build_meshsolution`, `StructElmer.gen_case` | `simu` (`solve_*`: also `output`) | Step 16 |
| `comp_coeff` of `LossModelJoule` / `LossModelWinding` / `LossModelProximity` | `output` / `simu` / `loss`, `simu` | Step 16 |
| `get_shape_pol`, `get_shape_xyz`, `plot`, `plot_animated` of `Mode` | `meshsol` | Step 16 |
| `XOutput.plot_pareto` | `solver` | Step 16 |
| `NotchEvenDist.get_notch_desc_list`, `NotchEvenDist.comp_surface` | `lam` | Step 16 (slot of a notch) |
| Parent of another object (`EEC.comp_fluxlinkage`, `MagElmer.solve_FEA`, the optimization solvers) | `container_or_parent(obj, None, ...)` | Step 16 |

Full list: `container_arguments.fallback_methods(gen_dict, Methods_new)`.

Deprecated function aliases (already warn in Phase 1, removed in Phase 2):

| Old path | New location | Added in |
|---|---|---|
| `Functions.MeshSolution.get_area` | `MeshSolution.get_area` | Step 6 |
| `Functions.MeshSolution.get_indices_limited` | `MeshSolution.get_indices_limited` | Step 6 |
| `Functions.Simulation.VarSimu.run_multisim_step` | `VarSimu.run_multisim_step` | Step 6 |
| (Step 8 moves, `get_logger` of Step 9) | | |
| `Plot.Pyvista.get_arrows_plt`, `Geometry.create_surface`, `FEMM.comp_FEMM_Jcus`, `FEMM.create_FEMM_bar`, `getattr_recursive`, `short_filepath` | none (dead code) | Step 8 group 1 |
| `Converter.MotorCAD.slotW23_H1` | none (not used by the rules) | Step 8 |
| `Converter.Utils.EquivalentError` | none (unused error) | Step 8 group 1 |
| Logger parent fallback (`classes_common.logger_context.get_logger`) | removed with the parent links | Step 9 (kept in Phase 1) |
| `labels`, `path_tools`, `init_environment`, `make_ndarray_equal`, `get_path_binary` (modules) | the same modules in `utils` | Step 8 group 13 |
| `GUI.log_error` (module) | `Tools.log_error` of the GUI package | Step 8 group 13 |
| `init_fig` (module) | `utils.init_fig` | Step 8 group 9 |
| `Plot.set_plot_gui_icon` (module) | `Tools.set_plot_gui_icon` of the GUI package | Step 8 group 9 |
| `Plot.get_color_legend_from_surface` | `Machine.get_color_legend_from_surface` | Step 8 group 9 |
| `LUTdq.comp_MTPA` (and its alias `Electrical.comp_MTPA`) | none (older EEC API, does not run) | Step 15 |
| `check_parent` | `classes_common.parents.container_or_parent` | Step 16 |

- [x] (2026-11-29) No deprecation period for the other legacy behaviours
      removed with the legacy layer, to describe in the migration guide (`-1` default, `None` everywhere, `as_dict` /
      `from_dict` / `copy` / `compare`, `init_dict=` / `init_str=`, legacy
      class names when loading files: kept for the `.json` files).

## Infrastructure

- [ ] (noted 2026-11-28) One pytest process for `Tests/New` Classes /
      Methods / Plot / Functions / Simulation / GUI together stopped at 83%
      without summary (exit 127, the process above 2 GB): run the folders
      in separate processes (each passes); look for the memory kept between
      tests (figures, Qt widgets, loaded machines).
- [ ] CI (no CI configuration in the repository yet): `pytest Tests/New/Classes`
      and `Tests/Classes`.

## Phase 2

### Open decisions, for the v2 release

Postponed by the maintainer (2026-11-29): settled before the v2 release, they
do not block the other Phase 2 increments.

- [ ] `init_dict=` constructor argument in `Methods_new` (Step 14).
- [ ] `PostLUT.run`: clearing the sub-outputs, not optional in the target
      model (Step 14).
- [ ] `path_tools.rel_file_path`: fixing it changes the saved paths (Step 8).
- [ ] Loss names of `LossFEA.run` and `LUTdq` / `ElecLUTdq` (Step 7, #751).
- [ ] GUI input validation design (Step 17).
- [x] (2026-11-29) Generators kept: none (16 modules deleted at the switch).
  - [x] `tools/gui/compile_ui.py`: `.ui` files and resources (checked in the v2 tree);
  - [x] (2026-11-30) Step 6: `gen_*.py` (64 modules) replaced by the fields of the classes
        (`float_field.py`, `spin_info.py`).
- [ ] Executables for Windows, Ubuntu and macOS: how to build them (below).

### Tasks

- [x] (2026-11-28, `release_v2`) Parent links removed from the pydantic
      classes: `LegacyModel` no longer sets `parent` (no `_parent`
      attribute, no `ParentList` / `ParentDict`, no parent type check); the
      rest of the legacy layer stays (None everywhere, `-1`, `init_dict`,
      custom setters, legacy errors). Method: the suites run on the
      dataclass backend with `ContainerFallbackWarning` as an error find
      the calls that read their container from the parents (the pydantic
      run alone misses the silent ones: a label without its index, a
      `None` container behind a broad `except`); then a static scan of the
      calls without arguments of the methods taking a container. Fixed:
  - containers passed: `Frame` / `FrameBar` (`machine` on `build_geometry`,
    `plot`, `comp_mass`, `comp_volume`, `comp_surface*`), `Skew.comp_pattern`
    (`lam`, `machine`), `Winding.comp_length_endwinding` (`lam`),
    `BoreSinePole` helpers, `OutLossModel.plot_mesh` (`out_loss`, `output`),
    the equivalent circuits (`machine` from `Electrical.run` down to
    `comp_R1` / `comp_R2` / `comp_K21` / `comp_skin_effect` /
    `comp_Phidq*` / `comp_Ld` / `comp_Lq` / `update_from_ref`), the d axis
    and mmf of the laminations, the slot and hole methods called by the
    losses, conductors, FEMM (`comp_FEMM_dict`, magnetization), Elmer,
    GMSH, MotorCAD rules (`rotor_bar`, `end_winding_lenght`), GUI
    (`SMHoleMag`, `PVentUD`, `SSimu`);
  - operating point: `InputVoltage.gen_input` stores `felec` and `N0`
    with the pole pair number of the simulated machine (the later
    `get_felec()` calls need no machine);
  - lamination labels: the callers pass the machine
    (`get_label(machine=...)`), FEMM uses the machine holding the drawn
    lamination (`lam_machine`, an edited copy);
  - `SlotW11` / `SlotW11_2` / `SlotW23` `_set_W3`: without the lamination,
    a changed `W3` clears `W1` and `W2` (constant tooth), recomputed by the
    next method given the lamination;
  - tests: `Tests/New/test_phase2_containers.py`; the parent-link tests
    check the Phase 2 behaviour on pydantic (`test_pyleecan_model`,
    `test_legacy_layers`, `test_custom_setters`, `test_lam_label`,
    `test_notch_container`).
  Results: `Tests/New` with each backend, the known failures only
  (`test_load_opti`, `test_post_var_simu`, the 2 collection errors of
  `Tests/New/Functions`; `test_save_OPM_retro` now passes on pydantic);
  the older generator tests, the same 136 failures as before. Benchmark
  (pydantic / legacy): `Segment()` 4.3 / 1.5 us, `LamSlotWind()` 58 / 123
  us, valid assignment 7.3 / 0.4 us, `build_geometry` Prius 29.3 / 6.2 ms
  (4.7), 37 files 1227 / 564 ms (2.2), electrical simulation 6.7 / 7.5 ms
  and 26.1 / 20.2 ms with PWM (0.9, 1.3), GUI page visits 645 / 567 ms.
- [x] (2026-11-28, `release_v2`) Bulk creation of the geometry objects
      (Step 18 acceptance: `build_geometry` at most 3 times legacy). The
      profile of the pydantic `build_geometry` (Prius): 28 % in
      `getattr_static` (`LegacyModel.__setattr__`, called for every
      assignment to find a replaced method), 33 % in the wrap validator of
      every field (`_legacy_values`: the class lookup of
      `legacy_object_value` for every number). Fast paths, same behaviour:
      the field names are checked before `getattr_static`; a number or a
      Pyleecan object skips the conversions of the other values (the
      complex and int rules of each field cached per class). Validation
      not skipped (no `model_construct`: the validation-skipping item of
      the Phase 2 plan is not needed). Results (pydantic / legacy):
      `build_geometry` Prius 14.4 / 6.5 ms (2.2), SCIM_006 12.9 / 5.4 ms;
      `Segment()` 3.6 / 1.4 us; valid assignment 2.8 / 0.5 us;
      `LamSlotWind()` 57 / 124 us; electrical simulation 5.96 / 5.6 ms and
      23.3 / 18.8 ms with PWM; GUI page visits 581 / 615 ms.
      The `--files` mode of the benchmark now times the load without
      `tracemalloc` (it slowed the Python code down unevenly: pydantic
      2.05 times legacy traced, 1.0 untraced: 323 / 328 ms for the 37
      files) and measures the memory in a second, traced pass (the peaks
      drop: the first pass included the caches it fills; legacy 1.3 MB,
      dataclass 1.2 MB, pydantic 3.1 MB).
- [x] (2026-11-29) Delete the dataclass backend (acceptance met 2026-11-28). The
      dataclass packages are sources of the pydantic ones today:
      `Functions_pydantic` is `Functions_new` with its imports rewritten
      (`generate_function_pydantic.py`), `GUI_pydantic` is `GUI_new`
      rewritten (`pydantic_gui_source`), the hand-written function modules
      (`HAND_WRITTEN_FUNCTION_MODULES`) live in `Functions_new`, and the
      vendored code is only in `Classes_new/_smoot`, `Classes_new/_swat_em`,
      `Functions_new/_smoot`, `Functions_new/_swat_em` (copies of the
      legacy folders; `Classes_new/_swat_em/datamodel.py` imports the
      legacy `Functions._swat_em`). Increments, one commit each:
  - [x] (A) (2026-11-29) vendored code: `src/pyleecan/_vendor/smoot/` and
    `src/pyleecan/_vendor/swat_em/` (the Phase 2 layout), the class and
    function parts merged, self-contained imports, `LICENSE` kept,
    `VENDORED.md`; the generators and `Methods_new` import it from there. In
    the generated code only the import lines of `LamSlotWind`, `Winding` and
    `OptiBayesAlgSmoot` change. Found: the new `datamodel` imported the legacy
    `Functions._swat_em`; the commits of the two forks were not recorded.
    Test: `Tests/New/test_vendor.py`. The legacy copies stay until the switch
    (history); a path already existing at its final name (`_vendor`) is
    deleted in a commit before the rename-only commit, git does not see a
    rename to an existing file;
  - [x] (B) (2026-11-29) functions: `Functions_pydantic` frozen, hand-written
    (`FUNCTIONS_FROZEN`), with `classes_common/retrocompatibility.py`. Simpler
    than the first plan (functions generator writing `Functions_pydantic`): the
    generator is deleted at the switch anyway, as for the methods, GUI and
    tests a legacy change is ported by hand. The generator modules stay for
    the migration map. `Functions_new` is no longer generated and is deleted
    with the dataclass classes (D);
  - [x] (C) (2026-11-29) GUI: `GUI_new` deleted, `GUI_pydantic` hand-written
    except its `Gen_*` modules (`generate_gui`, from the pydantic `ClassInfo`:
    same modules as before). The conversion passes of `generate_gui_new.py`
    stay for the migration tool. GUI tests (pydantic): 653 passed, 3 skipped;
  - [x] (D) (2026-11-29) classes: `Classes_new`, `Functions_new`, their support
    modules and dacite deleted; `BACKENDS` holds pydantic only; `Methods_new`
    imports `Classes_pydantic` / `Functions_pydantic`. The 281 generated classes
    are byte-identical before and after. The generators keep `Classes_new` /
    `Functions_new` as internal names of the pipeline (no such package). Last
    run of the dataclass suites with `ContainerFallbackWarning` as an error: only
    test calls without the optional `lam_label` (no library call);
  - [x] (E) (2026-11-29) tests: real imports (`pyleecan.Classes_pydantic...`), no
    `--backend`; `Tests/New/Cross` kept as legacy / pydantic until the switch; the
    test generator, the tests of the deleted generators and the generator tests
    failing for a long time (136 failures, 2 collection errors) removed:
    `Tests/New/test_*.py` 1463 passed, none failed. Two modules of
    `Tests/New/Functions` that never loaded (wrong import) run again and showed:
    - [x] folder mode: loading failed with the pydantic classes (`base_path` not
      handled): `load_folder` (`classes_common/legacy_values.py`), a missing file
      gives None and a logged error, as legacy;
    - `Functions_pydantic.Load.import_class` still loads a legacy class when given
      `"pyleecan.Classes"` (deprecated function, deleted with the aliases);
    - `test_post_var_simu` (known failure): its data file `.py` imports a legacy
      class, the case of the user functions given by their source (migration
      guide).
  Kept as is for now (Phase 2 layout, later): the names `Classes_pydantic`,
  `Functions_pydantic`, `GUI_pydantic`, `Methods_new` (renamed with the
  lowercase packages of the layout).
- [x] (2026-11-29) Absolute imports: `Classes_pydantic` (class generator,
      `import_style="absolute"`: the 281 classes are the former ones with their
      imports converted), `Functions_pydantic`, `GUI_pydantic` and
      `classes_common` (import lines only, 709 files).
  - the library imports a class from its module
    (`from pyleecan.Classes_pydantic.slot.slot_w11 import SlotW11`); the short
    form is for the users;
  - `_vendor/` keeps relative imports (self-contained); `Methods_new` too: it
    is inlined at the switch and the generator passes rely on its import
    forms; the modules at the root of `pyleecan` are rewritten at the switch;
  - enforced by `ruff` (`TID252`, `pyproject.toml`) and
    `Tests/New/test_absolute_imports.py`;
  - [ ] the `.ui` files still name the legacy widgets by relative headers
    (`......GUI/Tools/FloatEdit.h`): compiling one again writes a relative legacy
    import in its `Ui_*` module. To change with the GUI renames (Step 3).
- [ ] FEMM 5.0 instead of FEMM 4.2 (noted 2026-11-21, phase2_release.md
      Challenges): new `femm_pyleecan.handler` (today the COM interface
      `win32com` on Windows, wine on Linux); parallel runs on Linux;
      processes instead of the threads of `solve_FEMM_parallel`
      (`multiprocessing.dummy.Pool`): one FEMM instance per process, the
      inputs and results pickled (the `femm_pyleecan` objects are per
      worker already).
- [x] (2026-11-30) Git history at the switch to the final layout (decided 2026-11-29: the
      methods stay inlined in the class modules, octopus merge). Git finds
      the renames per commit, so a rename and its content change are
      separate commits, starting from the legacy files (untouched until
      the switch) and going once to the final paths:
  - class modules: one branch per method rank (37: the most methods in one
    class); branch k renames the k-th legacy method file of every class to
    the final class module (rename-only commit), then indents it
    (whitespace-only commit); octopus merge of the branches (the methods
    concatenated in the order of the class module);
  - migration side: a branch renaming `Classes_pydantic/...` to the final
    paths (rename-only commit), then a marker line added to each file (a
    merge parent identical to the result takes the whole blame);
  - final merge of both (legacy side first parent) with the final content;
  - the indentation commits listed in `.git-blame-ignore-revs`;
  - same technique for the modules merged from several functions
    (`femm_pyleecan`, `gmsh_pyleecan`, `pv_plotter_pyleecan`,
    `utils.geometry`, `dqh_transformation`); the files kept one to one
    (functions, GUI, tests) need one rename branch and the migration side;
  - on a side branch merged with `--no-ff` (the rename-only commits do not
    import: `git bisect --first-parent`), never squashed, upstream
    included; a legacy folder differing only by the case of its new name
    moves completely in the rename commit (Windows);
  - the last commit with legacy tagged; mapping old path -> new path
    committed.
  Prototype in a throwaway clone (2026-11-29; whole-tree renames, blame of
  10 class modules, 3663 lines):

  | `git blame` | legacy commits | migration commits | switch commits |
  |---|---:|---:|---:|
  | default | 1 % | 38 % | 62 % |
  | `-w` | 62 % | 37 % | 1 % |
  | `--ignore-revs-file` | 60 % | 38 % | 3 % |

  With one indentation commit after the octopus merge instead of one per
  branch, `--ignore-revs-file` gives 53 % legacy. Limits: `git log
  --follow` follows one method of the class only; GitHub (checked
  2026-11-29, temporary branch of the fork, also checked by the maintainer, deleted):
  the blame pages of 3 class modules load in 2-3 s, use
  `.git-blame-ignore-revs` of the branch viewed, and give the same years
  as the local blame (`Lamination`: 1168 of 1822 lines from 2018-2024).
- [ ] Check the imports (time and side effects) of the common use cases: main
      simulations, the machine GUI, the main plots. Today
      `import pyleecan.definitions` loads matplotlib and the user configuration
      (`get_config_dict`). (The config file is already written only when its
      content changes, atomically: done in Phase 1.)
- [ ] Executable: uv does not build executables, but it replaces most of the
      legacy `generate_pyleecan_exe.py` (clone, virtual environment,
      requirements):
  - `uv sync --frozen`, then `uv run --with pyinstaller pyinstaller pyleecan.spec`;
  - the `.spec` is rewritten: no hardcoded `site-packages` paths (covered by
    `pyinstaller-hooks-contrib`), no `Class_Dict.json`, hidden imports updated
    to the new package names;
  - the Inno Setup script (`pyleecan.iss`) and the icon are kept; the version
    is read from `pyproject.toml`;
  - the spec bundles `src/pyleecan/data` (a `datas` line);
  - v2: Windows, Ubuntu and macOS (requested 2026-11-29, to discuss).
    PyInstaller does not cross-compile: one build per system (for example a
    CI job per system). To settle: installer format per system (Inno Setup
    is Windows only), code signing (macOS notarization), FEMM (Windows COM,
    wine on Linux, see FEMM 5.0), gmsh / pyvista binaries.
- [ ] Data (decided 2026-11-29: `Data` becomes `src/pyleecan/data/`, inside
      the package). Today nothing is copied at install time: the first
      import of `pyleecan.definitions` (`get_config_dict`) calls
      `init_user_dir`, which copies `Machine`, `Material`, `Plot` and `GUI`
      to `USER_DIR` (`%APPDATA%/pyleecan`, `~/.local/share/pyleecan`), where
      the GUI reads them. At the repository root, the data would not be in
      the wheel (no material for a pip install).
  - [x] (2026-11-30) **Release blocker**, data loss (legacy too): `update_user_dir` deleted the
        four folders of `USER_DIR` when the version changed. Now nothing is deleted nor
        replaced:
        - library read in the package, never written (GUI: a library material edited or copied
          is saved in the folder of the user, not deleted; a machine is not saved there);
        - `USER_DIR/machines` and `materials` hold the files of the user only; the GUI lists the
          materials of the library and of the user (same name: the one of the user);
        - v2 has its own folders and `config.json` (changed values only): v1 erases `Machine` and
          `Material` when it finds another version in `main_config_dict.json`, which v2 only
          reads; the files of the user are copied from the v1 folders once, the ones of the v1
          library being recognized by content (`utils/v1_library.json`, every version in git);
        - nothing written by an import (configuration, folders, log); macOS folder; a config
          file that can't be read, or a folder not available, does not lose the values.
  - [ ] `WGuiOption.change_matlib_dir` calls `DMatLib.load_mat_ref` and `add_machine_mat`, which do
        not exist (also in v1).
  - [ ] `Pyleecan.log` grows without limit (84 MB seen): rotation.
  - [ ] `DATA_DIR` callers (127 modules of `Tests/New`, tutorials): through
        one helper; tests: fresh start, upgrade from v1 with user files,
        read-only package folder.
- [x] (2026-11-30) Packaging: wheel of 10 MB (44 before: it held the 114 MB of `Results`), without
      the `.ui`, `.qrc` and images already compiled; `tests/repository/test_packaging.py`
      compares it with the files in git.
      - Found: with its declared dependencies the package could not import a machine (meshio,
        pyuff, pyvista, scikit-learn were developer groups; `distutils`, gone in Python 3.12,
        came from setuptools). meshio, pyuff and pyvista are dependencies (as v1); gmsh,
        scikit-learn, deap, pymoo and smt are extras, imported when used
        (`utils/optional_module.py`); `black` removed.
      - Wheel installed in a clean Python 3.12: machine loaded, geometry, GUI opened.
      - Default results in `USER_DIR/results` (they were in the package);
        `PYLEECAN_USER_DIR` changes the folder of the user.
      - Developers: `uv sync --all-extras` (the extras were dependency groups).
- [x] (2026-11-30) Tests: coverage of the fast tests (74 % of 77 700 statements): slot 92, _core 91,
      geometry 87, gui 86, utils 83, machine 78, mesh 68, simulation 67, material 66,
      scidatatool 64, post 58, import_data 53, output 49, magnetics 48, elmer 47, interfaces 46,
      converter 40, loss 39, electrical 34, force 32, optimization 24, structural 15 (the
      last ones: FEMM, long or skipped tests). Nothing: `run_gui`, vendored smoot and the swat_em
      plots.
  - [ ] 39 skipped tests, reasons of v1 kept ("Work in progress", "failed in v1") or "without a
        reason": to try one by one (some run FEMM), then fix or delete.
  - [ ] FEMM tests: Step 11 (FEMM 5.0); LUT and MTPA tests (8 of the skipped ones): Step 12 (`LUTdqGrid`).
  - [ ] webinar notebooks using classes removed in v1 already (Step 9).
  - [x] flaky GUI tests (random values): seeded.
- [x] (2026-11-30) First CI runs (4), all jobs green at the last one (3 to 6 min each). Found: 8
      GUI tests running FEMM without the marker (now refused by `tests/conftest.py`; on Windows
      they waited for a message box), capitals of file names (Linux; checked by
      `tests/repository/test_names.py`), one exact comparison of floats, VTK crashing without
      graphic driver (Windows: `pyvista/setup-headless-display-action`).
  - [x] the 5 "new machine" GUI tests split from their simulation (Step 6).
- [ ] Repository layout: see the tree and table of phase2_release.md (decided
      2026-11-29). Functions:
  - `converter/utils/`: the 22 MotorCAD rules, `rule_functions`;
  - `scidatatool/utils/`: the SciDataTool helpers, `dqh_transformation`,
    the plots;
  - `geometry/utils/`: `cut_lines_between_angles` (takes lines);
  - `interfaces/`: `femm_pyleecan` with its handler, `gmsh_pyleecan`,
    `pv_plotter_pyleecan`;
  - `_core/`: `load`, `save`, `Load`, `Save`, retrocompatibility;
  - `utils/`: `labels`, `init_fig`, `geometry` (the rest), `path_tools`,
    `init_environment`, `get_path_binary`, `make_ndarray_equal`,
    `gen_phase_list`; test: no import of a class package;
  - `gui_option`: class package kept, or `gui/option` if importing it does
    not load Qt;
  - `class_lookup` walks the explicit list of the class packages.
- [x] (2026-11-29) Public import form `from pyleecan.slot import SlotW11`
      (today `from pyleecan.Classes_pydantic.slot import SlotW11`): the class
      generator writes lazy sub-package `__init__.py` files
      (`subpackage_init`, `classes_common/lazy_classes.py`; `__all__` and
      `TYPE_CHECKING` imports for the checkers). The generated classes are
      unchanged and keep importing each other by module. Checked: the 281
      classes, each as the first import of a new process; test
      `Tests/New/test_lazy_classes.py`.
- [x] (2026-11-29) Class module names without `_` before a number
      (`class_module_name`): 63 modules (`slot_w11`, `slot_w11_2`, `slot_m10`,
      `hole_m50`, `hole_m52r`, `slot19`, `slot_ud2`, `arc1`, `cond_type11`,
      `simu1`, `ref_line3`, `opti_gen_alg_nsga2_deap`...). `data_1d` (special
      name) kept; `_2` of `SlotW11_2` is in the class name. Checked: the
      other changes of the commit are the names only. Also `machine_syrm`,
      `slot_w_lsrpm`, `hole_m_lsrpm` (`SPECIAL_MODULE_NAMES`).
- [ ] User documentation, tutorials and release note with the public import
      form (at the switch).
- [x] (2026-11-29) Migration map: `tools/migration/pyleecan_migration/migration_map.json`
      (`build_migration_map.py`): 1678 imported names (classes, functions, errors,
      constants, SciDataTool as an external package), 374 modules, 281 classes
      (positional order of the v1 constructors), 857 methods with other
      parameters (containers, and 6 made required), the behaviours changed.
      Every target is checked in the current code; 3000 of the 3024 imports of the
      legacy tests and tutorials are covered (the others: classes no longer
      existing in v1, generators). Found while building it:
      - [x] `StructElmer` crashed when meshing with the new classes (`self` in a
            static helper) and raised an undefined `ElmerProcessError` (now
            `RuntimeError`); `LamSlotMag.get_all_mag_obj` with `Brm20_matrix` only
            (legacy bug); `Tests/New/test_undefined_names.py`;
      - [ ] `EEC_PMSM.comp_BEMF_harmonics(is_test=True)` calls itself by an
            undefined name and has no `self` (developer code, legacy too);
      - [ ] constants of the method modules given as keyword-only defaults by the
            generator (`MAXSEG_default=5`, `CHAR_LIST=[...]`): to write as class
            or module constants once the classes are hand-written.
- [x] (2026-11-29) Migration tool: `tools/migration/pyleecan_migration`
      (`pyleecan-migrate`, no dependency, run with `uvx`), `GUIDE.md`. Text edits
      from the AST, what is not safe is reported (kinds: container, maybe, parent,
      constructor, removed, import, string, file...). Converted legacy tests run
      on the pydantic classes (`MigrationMap(paths=...)` gives the current
      packages): Methods 1557 of 1580, Functions 41 of 50, Plot 257 of 261, GUI 602
      of 653. Left: containers not in the expression, legacy attributes
      (`_run_func`, `_keeper_str`), widgets taking their container, tests of
      deleted functions. Found while testing:
      - [x] objects of a user class could not be loaded (class unknown): classes
            defined outside pyleecan registered by name (`ClassLookup.register`);
      - [x] `MagFEMM` read its Lua scripts in the legacy `Functions`; four tests
            imported legacy constants;
      - [x] (2026-11-29) CSV classes of the users: `pyleecan-migrate classes`
            (`pyleecan_migration/classes.py`, standard library only, no code of the
            generators). New class: pydantic module with its methods, containers as
            arguments; modified pyleecan class: subclass with the changes only, found
            with `v1_classes.json` (written by `build_migration_map.py`). Checked on the
            281 CSV classes of pyleecan converted as user classes: same fields, types,
            defaults, limits, units as the pydantic classes, and for the 20 or so slots
            and holes of the reference machines the same values of 10 methods
            (`Tests/New/test_migration_classes_v1.py`, deleted at the switch; unit tests
            kept in `test_migration_classes.py`). `pyleecan.model` (written at the
            switch): `PyleecanModel`, `NDArray`, `Complex` for the user classes; it is
            the legacy layer until Step 5.
      - [x] found with it: constructor arguments in parentheses were badly converted;
            `import_class("pyleecan.Classes", "X")` becomes an import; constants of the
            v1 methods written in the converted code;
      - [x] `.h5` files (2026-11-30);
      - [ ] before the release: the tool published with the package (uvx path of
            the README).
- [x] (2026-11-30) At the switch: `pyleecan/__init__.py` gives `load` (lazy), `pyleecan/errors.py`
      gives the shared errors.
- [x] (2026-11-29) Tree of the switch: `tools/migration/switch_tree.py` writes the v2
      tree from the branch (1731 files, nothing hand-edited afterwards). Checked in a
      throwaway folder: the 785 modules import, every `pyleecan` import of the code and
      of the tests exists (local ones included), tests run from the v2 tree: core,
      slot, machine and others 5318, GUI 653, plots 254, simulation and validation
      (tests under 5 s) 159 passed; failures: those of the branch only.
- [x] (2026-11-29) History of the switch: `tools/migration/switch_history.py <branch>`
      writes the commits on a new branch (about 200 commits, 5 min), the working tree and
      the current branch are not touched. Tried in throwaway clones:
      - checkout on Windows clean (lowercase folders), wheel built (1334 files), tests of
        the branch pass (5392, short ones without GUI and plots);
      - one octopus merge of the 64 branches loses lines in the largest classes (the default
        diff does not find the lines of one method in a whole class, `--minimal` does):
        the branches are merged **two by two** instead. Blame with `--ignore-revs-file`
        of 18 class modules, the 12 largest included: legacy 72 % (octopus 50 %),
        migration 21 %, switch 7 % (octopus 29 %);
      - other files (octopus run, they do not change): functions 78 % legacy, GUI 97 %,
        tests 89 %, tutorials 100 %;
      - `_vendor`: 100 % migration (vendored in November 2026, no v1 history);
      - tutorials converted by the migration tool, imports only (the rest is Step 9);
      - `CLAUDE.md` replaced by `tools/migration/CLAUDE_v2.md`.
      Blame checked on GitHub by the maintainer.
- [x] (2026-11-30) Switch done on `release_v2` (196 commits, 1735 files): tag
      `v2-before-switch`, branch `legacy` (upstream `master`). On Windows the
      `__pycache__` and ignored folders are removed or moved first, otherwise the old
      folders keep their capitals; other clones have to do the same before pulling.
      User class converted by `pyleecan-migrate classes` built with `pyleecan.model`
      (same values, limits, save and load). Tests: 6434 passed, none failed (GUI, plots and short
      simulations included; long, FEMM and tutorial tests not run).
  - [ ] before the release: tag and branch `legacy` published (GitHub).
- [ ] Optimization, bugs found by running the validation tests from the v2 tree (also on
      the branch, not caused by the switch; the long tests were not run before):
      - [x] `OptiGenAlgNsga2Deap.solve` read `_setter_str` (removed): `setter`;
      - [x] lambdas given by their source can use `random`, as in legacy;
      - [ ] `XOutput.plot_pareto...` (`test_Binh_and_Korn`, `test_zdt3`): `NoneType` has no
            attribute `plot_pareto` (parent read, `output/xoutput.py`);
      - [ ] `XOutput._get_symbol_data_` called with an argument too many
            (`test_opti_varopti`);
      - [ ] Bayes tests: `Option random_state has not been declared` (vendored smoot and
            installed smt version).
- [x] (2026-11-30) Step 5, v1 methods of the base:
      - `copy()`: 374 calls of the code and tests replaced by `model_copy(deep=True)` (found with
        `ty` and a trace of the tests, the other `.copy()` read one by one); the name raises an
        error, the `copy` of pydantic being shallow.
      - `compare()`: `==`; `_core.equality.differences` gives the paths of the differences
        (loader, multi-simulation, tests).
      - `init_dict=`: `model_copy(deep=True)`, `from_dict`, or `Class.from_object(other)` (new:
        class changed, the shared fields copied). `init_str=`: `load`.
      - `_package` and the headers "generated, do not edit" removed; `ClassInfo` gives the
        sub-package; base `get_logger` removed (`get_logger(obj)`).
      - Migration tool: `copy`, `compare`, `init_dict=obj.as_dict()`.
      - Speed as before the switch (Segment 3.4 us, `build_geometry` 13.5 ms, copy of the Prius
        0.2 ms, 37 files 75 ms); full benchmark once `as_dict` is removed.
- [x] (2026-11-30) Step 5, value conversions sorted (agreed by the maintainer):
      - kept, in `PyleecanModel`: integral float for an int, real number for a complex (now
        converted: files have "0j" where v1 wrote "0"), function given by its source, array given to an
        `ImportMatrix` (`field_values.py`), custom setters, `CheckTypeError`... (`validation_errors.py`);
      - loading only (`loading.py`, context of `from_dict` / `load`): unknown keys ignored, None
        kept, file named for an object (None for a missing one, in a list too);
      - removed: method replaced on an object, None in a list of objects (`XOutput.output_list`
        is typed `list[Output | None]`).
      - `LegacyModel` keeps `as_dict`, `from_dict` (Step 8) and `_set_None` (Step 6).
      - One validator per field, its conversion found once: Segment 3.4 -> 2.6 us, `build_geometry`
        13.5 -> 10 ms, 37 files 75 -> 60 ms.
  - [ ] GUI tests with random values (`uniform`): `test_pw_slot16` fails from time to time
        (impossible geometry, `IndexError` in `SlotW16._comp_point_coordinate` not caught by
        the widget): fixed values (Step 7), error of the class (Step 6).
- [x] (2026-11-30) Step 5, `None` and `-1`. Measured first on the tests and the library
      (1184 fields, 376 optional): `-1` used by two tests only; None in fields not optional
      came from the files (170 fields), the GUI (500, "not filled yet") and the code (20).
      - 83 more fields are optional: magnets of the holes, frame, shaft, winding, conductor,
        slot of a lamination, material properties, what the methods test; not the parts of
        `Output` nor `Simulation.machine` (never None, `PostLUT` empties them instead).
      - None refused elsewhere (constructor, assignment), `-1` too.
      - Incomplete objects (`_core/incomplete.py`): the None of a file are kept as in v1;
        the GUI allows them (`allow_incomplete`, `_set_None`) until Step 6.
      - `ty`: 2476 diagnostics before, about 2880 after, outside the GUI (an optional field
        read without check); they go with Step 6.
      - [x] (2026-11-30) Step 6: GUI on a working copy, `allow_incomplete` and `_set_None` removed.
        - [x] (2026-11-30) Layer: `gui/tools/draft.py` (copy of the object, empty fields and
              refused values, no Qt, no global switch), `gui/tools/float_field.py` (widget
              and field: unit, help, limits of the class; red or orange border),
              `sw_slot/slot_page.py` (base of the slot pages).
        - [x] (2026-11-30) Trial page `PWSlot10` (about 300 lines less, with its `gen_*`). Changes
              for the user: a value under the minimum is refused with the message of the
              class (it was replaced by the minimum); a value not edited is not rounded to the
              digits of the widget; H1 >= 90 degrees refused in radians only (in m too
              before); choosing a wedge material asks to save; a page which is not valid
              can't be left forward by the list of steps either; a new slot keeps
              the defaults of the fields not shown (`is_bore` was None).
        - [x] (2026-11-30) Trial accepted: the other pages. Missing fields shown only after a
              first Next (or Plot); wrong values at once.
        - [x] (2026-11-30) Slots: 17 winding slots, 10 magnet slots, circular notch, 4 poles
              (`SlotPage`, `ToothPage`, `WedgeTypePage`, `MagPage`, `KeyPage`, `PolePage`),
              `SWSlot`, `SMSlot`, `SWPole`, notches; 32 `gen_*` files less.
              `test_slot_pages.py`: every page, and unit of every field.
              Bugs found: units of `SlotW12.H1`, `SlotW63.H1`, `Magnet.Lmag` in the classes;
              degrees of the page of `SlotW63` read as radians; a slot without geometry
              stopped its page with an error; constant tooth (`SlotW11`): a wedge was added,
              and W1, W2 did not follow the other fields; key of a notch without size
              accepted; first page of a pole: no "save?" question; notches: values lost when
              another one is removed.
        - [x] (2026-11-30) The 5 "new machine" tests run without FEMM (the simulation apart).
        - [x] (2026-11-30) Holes: 12 pages (`HolePage`, `MagnetsPage`), `WHoleMag`, `SMHoleMag`;
              `gui/tools/draft_page.py`, base of all the pages; `test_hole_pages.py`. The
              materials (wedge, void, magnets) and the magnetization are set in the machine
              directly, and the draft follows (the library dialog replaces the renamed materials
              in the machine: an edit put the old material back, in the slot pages of the
              increment before).
              Bugs found: two equal holes edited together, removing a hole shifted the others,
              magnet shared by the holes added, checkbox of the magnets of the hole 51 (error),
              hole 51 of a LSPM without magnets, output of the hole 62 not updated, unit of
              `HoleM63.W0`, NaN accepted (holes and slots), first hole of a new SyRM with
              magnets, no "save?" question for the hole shown first.
        - [x] (2026-11-30) Conductors (`CondPage`), bars (`BarPage`, `SBar`); winding: limits and
              help of the spinboxes from the class (`gui/tools/spin_info.py`), its values are
              always valid. `Conductor.ins_mat` is optional (bars). `test_cond_pages.py`.
              Bug found: conductor 11 without insulation (thickness None, not computable).
        - [x] (2026-11-30) Ventilations (`VentPage`), bores (`BorePage`), their dialogs;
              `empty_object`; `test_vent_bore_pages.py`. Bugs found: CHANGELOG.
        - [x] (2026-11-30) Dimensions: one draft for each of the stator, rotor, shaft and frame;
              the radii of the shaft and frame follow. A shaft needs a radius, a frame a width.
        - [x] (2026-11-30) Lamination; machine type, slot number (limits of the class);
              simulation and materials (`DirectDraft`: checked before the run and the save).
        - [x] (2026-11-30) `allow_incomplete`, `_set_None` and the last `gen_*` files removed. An
              empty field only comes from `set_empty` (drafts, machines to fill: `empty_all`) or
              from a file; `incomplete_allowed` (context manager) for `from_object` and the tests.
              The fixture of `tests/gui` which accepted None everywhere is removed.
        - [x] (2026-11-30) `gui/tools/w_import`: only `WImportExcel` kept, the rest (not used)
              deleted.
        - [ ] `PWSlotUD`, `PHoleMUD` (from a file, no field) still edit the object itself.
        - [ ] The GUI without `allow_incomplete`, which is still called by `DMachineSetup`.
      - [ ] Step 8: what loading an incomplete file gives (today None kept, no message).
      - [ ] migration tool: `field=-1` in a constructor removed (same default), `field=None`
            in a required field reported.
- [x] (2026-11-30) Step 5, parent fallbacks: `container_or_parent`, `ancestor_with`,
      `get_machine_from_parent` and `_core/parents.py` deleted. Rule: a container is a
      required keyword-only argument of every class of a family (`Slot`, `Hole`,
      `Winding`, `LossModel`...) when a method of the family always needs it (about 730
      methods); it stays optional when the need depends on the other arguments or fields
      (winding methods when `Zs` or `p` is given, labels, `plot_schematics`, conductors,
      `Simulation.run`, `VarLoad.set_OP_array`). Checked by `tests/repository/test_containers.py`.
      `Notch` is no container of its shape any more: its `get_Rbo`, `get_Ryoke`,
      `get_label`, `is_outwards` are deleted.
      Bugs found (calls reading the parents in v1, broken since the links were removed):
      - [x] `Loss.run` gave no output to `comp_all_losses`, `ElecLUTdq.run` to
            `solve_power` / `solve_MTPA`, `InputFlux` to `OutMag.store`;
      - [x] `ElecLUTdq.comp_LUTdq` used the machine and speed of `LUT_simu` instead of
            those of the simulation; `VarLoadVoltage` had no simulation for its inputs;
      - [x] containers not given: `StructElmer.gen_case`, `FrameBar.build_geometry`,
            `Bore.merge_slot`, `LamSlotMultiWind.comp_mmf_dir` / `comp_mmf_unit`, magnet
            losses of a `HoleUD`;
      - [x] `OPslip.get_felec` needed `p` with `felec` given and `N0` None;
      - [ ] `MachineSIPMSM.check` read `w_slot` and `Hscr` (do not exist, also in v1):
            replaced by the mechanical radius, but `Machine.check` never ran, see below;
      - [x] (2026-11-30) `Machine.check`: infinite recursion for most machines, `shaft.Drsh` without
            shaft (`super(type(self), self)`, also in v1);
      - [x] 14 of the 37 machines of the library were refused by `Machine.check`. [x] (2026-11-30) five
            checks fixed (both Jaguar, SCIM_010, LSRPM_001, slotless_M18 accepted), SPMSM_002
            corrected. Refused on purpose (agreed): SCIM_006, SCIM_L2EP (ring larger than the
            bore, real values unknown), SPMSM_LamSlotMultiWind (magnets which touch). (2026-12-01)
            `Wins_cond` of four machines and `p` of the cage of LSPM_001 corrected;
      - [ ] `EEC_LSRPM.comp_parameters`: unfinished in v1 (`self.N0`, `comp_fluxlinkage`
            of the magnetic model): finish or delete;
      - [ ] `EEC.comp_fluxlinkage`: its simulation took the result path of the simulation
            of the machine; to give as an argument if needed;
      - [ ] tutorials: containers to give (`07_tuto_loss`, `tuto_efficiency_map`: Step 9).
- [x] (2026-11-30) Errors of the v1 imports: `_core/v1_imports.py`, last finder of
      `sys.meta_path` (asked only when a pyleecan import fails); the v1 packages are
      empty modules, so `import pyleecan.Classes` alone passes, anything imported
      from it raises `V1ImportError` (a `ModuleNotFoundError`). Table
      `v1_imports.json` written from the migration map (`build_v1_imports.py`).
      `SciDataTool` imports are not checked (the library can be installed); v1
      methods removed from a class give the usual `AttributeError`.
      Found with it: ten names of `Functions.load` were converted to `from pyleecan
      import ...` (only `load` is there), now `pyleecan._core.io.load`; every target
      of the map is checked by `tests/repository/test_v1_imports.py`.
      Deleted: `LUTdq.comp_MTPA`, `EquivalentError`, `DEPRECATED_RULE_FUNCTIONS`.
  - [ ] Step 8 (executables): `v1_imports.json` in the data of the PyInstaller spec.
- [ ] Migration from v1 without fallback (decided 2026-11-29; phase2_release.md
      Step 9). Sources of the map: the class locations (`class_module_paths`),
      `MOVED_FUNCTIONS`, `MERGED_MODULES`, `MOVED_MODULES`,
      `DEPRECATED_MODULES`, `REMOVED_FUNCTION_ALIASES`, `NEW_METHODS`,
      the interface objects, `container_arguments.fallback_methods`, the
      errors. To extract before the generator is deleted. Old names in
      objects saved in files too (functions given by their source, `.py`
      paths of `ParamExplorer` / `DataKeeper`).
- [x] (2026-11-30) Files of v2 done: `_core/io/encoding.py` (markers `{"__array__": ...}`,
      `{"__complex__": ...}`...), `loader.py`, `saver.py` (file written then renamed: an
      interrupted save keeps the previous one); `as_dict`, `from_dict`, `LegacyModel` and the
      `.h5` / `.pkl` / `.json.gz` writing removed; `load` takes a path or the data of an object;
      `model_dump_json` / `model_validate_json` are exact too. In folder mode the object saved
      is no longer written twice (11 files instead of 12). Time of 37 machines: save 30 ms
      (v1: 75), load 60 ms (v1: 33).
      Tried on a v1 `.h5` of 2020 (webinar): converted by `pyleecan-migrate files`, loaded.
  - [ ] a file with a function given by its source runs it when it is loaded (also in v1): say
        so in the documentation.
- [x] (decided 2026-11-29) Format of the v2 files. Requested 2026-11-29: orjson for every save and
      load, no `.h5` saving, no pickle. Decided: no pickle files (never
      needed by the workflow; a pickle runs code when it is opened, and depends
      on the module paths), objects kept picklable in memory (processes of FEMM
      5.0, `init_fig` copies a figure with it); `.h5` read by the migration
      tool only; one format, orjson with the large arrays in base64.
      Measured 2026-11-29 (pydantic classes):
  - 37 machine files [ms]: `model_dump` 18.5 + orjson 0.7, against
    `model_dump_json` 13.6; orjson loads 1.7 + `model_validate` 53.5, against
    `model_validate_json` 58.0: the validation dominates, orjson changes
    little; compact JSON 505 kB, indented today 968 kB;
  - array of 4 million floats (write / read ms, size): orjson 185 / 515, 78
    MB; `json` 1451 / 1159, 82 MB; `.h5` 16 / 9, 30 MB; zip of `.npy` 13 /
    11, 30 MB (orjson is fast but writes text, not binary);
  - orjson writes NaN and infinity as `null`, refuses to read them, and
    refuses complex values and arrays;
  - bug: `model_dump_json` / `model_validate_json` lose data today:
    `ImportMatrixVal(value=[1, nan, inf])` comes back as `[1.0, None, None]`,
    a complex array as strings (`save` goes through the legacy `as_dict`,
    not concerned): to fix whatever the format, test of exact round trip
    (NaN, infinity, complex, integer, empty and N-D arrays).
  - binary arrays, second measure (file written and read, 32 MB array, real
    or complex with NaN: exact in each case; write / read ms, size): orjson +
    base64 94 / 66, 43 MB; `json` + base64 141 / 75, 43 MB; `ormsgpack` with raw
    bytes 22 / 10, 32 MB; zip of `.npy` 12 / 8, 32 MB; 37 machine files (text
    part only): `json` 5.0 / 5.3, orjson 0.9 / 1.6, `ormsgpack` 0.5 / 1.5;
  - Decided (2026-11-29): one format, `.json` written with orjson; small arrays
    as lists (readable), arrays above a size in base64 (`dtype`, `shape`,
    `data`); NaN, infinity and complex scalars encoded explicitly. A zip of
    `.npy` only if results of several GB make the base64 too slow (3 s per
    GB to write).
    `SSimu` (GUI) saves `Result.h5` today, about 10 tests use `.h5`;
    Folder mode kept (it splits the dictionaries before the writing: only
    the two `dump` calls of `save_json` change); `.json.gz` read, no longer
    written. `orjson` becomes a dependency (wheels to check for Python 3.11
    to 3.14 on the three systems).
- [ ] Contributors' migration tool, `tools/migration/` (decided 2026-11-29),
      with its own `pyproject.toml` so that it runs without cloning the
      repository (`uvx --from "git+<repository>#subdirectory=tools/migration"`):
      the generator reads the
      whole legacy tree and holds pyleecan-only tables (`LEGACY_FIXES`,
      `MOVED_FUNCTIONS`); the tool converts the CSV files, methods and
      functions of a contributor only, against the v2 classes, with the
      migration map.
- [ ] snake_case package and module names (noted 2026-11-28, phase2_release.md Phase
      2): inventory of the CamelCase names left (the `Functions` folders,
      the `Methods_new` class folders, the GUI dialogs, widgets and their
      `.ui` / `Ui_*` files); one rename table old -> new used for the
      migration map, the release note and the rename-only commits.
- [ ] Types package by package (Step 6): `[tool.ty.src] include` of `pyproject.toml` lists the
      packages without error, checked by the CI (`ty check`, version of `uv.lock`, Python 3.11).
      Start (2026-11-30, without the GUI and `_vendor`): 2892 diagnostics, 1349 of them
      `unresolved-attribute`.
  - [x] (2026-11-30) `_core` (25), `geometry` (83). The methods of the daughter classes which a base
        class calls are declared under `TYPE_CHECKING`; `Surface.needed_point_ref`; the default
        colors are in the signatures (no `__defaults__` edited). Four `ty: ignore`: JSON methods
        of `PyleecanModel` (arguments of pydantic not supported), class of an `Arc3` changed.
        Bugs found: CHANGELOG (`SurfRing`, `SurfLine.scale`, `Arc.draw_FEMM`).
  - [x] (2026-11-30) `slot` (611). Dimensions without default value in the 7 classes having None
        (agreed): given to the constructor, empty when a file does not have them
        (`incomplete.pop_empty`) or in an `incomplete_object` (GUI, Motor-CAD converter). `SlotW11()`
        raises an error, so `SlotW11().plot_schematics()` too, while the 40 other slots and holes have
        default dimensions: to review. `Ndisc` accepted by every slot (same signature as `Slot`).
        `remove_legend`; `HoleMag._without_magnet`. Bugs found: CHANGELOG.
  - [x] (2026-11-30) `machine` (396). None kept for `slot`, `winding`, `conductor`, `magnet`...
        (agreed): `needed_slot()`, `needed_winding()`, `needed_conductor()`, `needed_magnet()`,
        `needed_pole_pair_number()`, `_core.check.needed(value, name)` raise a clear error.
        `ty: ignore` on 7 `plot` (each class has its own options) and `WindingSC.comp_periodicity`:
        to unify. Bugs found: CHANGELOG.
  - [x] (2026-11-30) `elmer`, `post`, `force`, `material`, `utils`, `structural`, `import_data`,
        `optimization`, `magnetics`, `interfaces` (about 190). The CI checks with Python 3.11, whose
        numpy (and its types) is not the one of 3.14: check with both. Two short FEMM tests run
        (mesh solution in parallel), Elmer not run.
        The CI runs on Linux, without `win32com`: checked with the Linux packages of `uv.lock`
        (`uv pip install --python-platform x86_64-manylinux_2_34 --target`, `ty --extra-search-path`).
  - [x] (2026-11-30) `scidatatool` (356). `normalizations` never None (agreed: None given or in a
        file is `{}`, `_none_is_default`); `needed_axes()`, `needed_values()`. Run time of 12
        operations, old and new code by turns: -5 % to +2 % (limit agreed: 5 %).
        `DataPattern.rebuild_indices` may be None (found by the tests). To see:
        `np.any(freqs1) < 0` in `DataFreq` (never true, the negative frequencies are not refused).
        Two tests of `test_winding_meth.py` depended on the order of the tests.
  - [x] (2026-11-30) `converter` (245). `winding_layer.P_to_other` is not written (as in v1).
  - [x] (2026-11-30) `electrical` (256): the EEC and look-up table validation tests are still to run.
  - [x] (2026-11-30) `loss` (161), `output` (179). Regressions of the migration found by `ty` (worked in
        v1): `XOutput.plot_multi`, `plot_generation` (one `self` too many), key of `NotchEvenDist`
        (`get_label`, `is_outwards` of `Notch`). Each bug of the changelog checked in `legacy`.
  - [x] (2026-11-30) `simulation` (103), `mesh` (146): `needed_OP()`, `needed_mesh()`. To see: area of
        a triangle with 3D coordinates (`UnboundLocalError`), 2D `MeshMat` converted to VTK.
  - [x] (2026-11-30) GUI, first part: `run_gui`, `gui/tools` (112), folder by folder (agreed); the
        `ui_*` modules excluded. Enums of Qt with their full name in the whole GUI (141,
        `Qt.CheckState.Checked`, each one checked to be the same object). `update()` of 9
        widgets renamed `update_widget()` (agreed): the one of `QWidget` repaints.
        The 5 `test_*_femm` of `tests/gui/dialog/d_machine_setup/new_machine` failed when the other test
        of the class was run before (file left): fixed, run with FEMM (passed).
  - [x] (2026-11-30) GUI, second part: `gui/dxf` (50), `gui/dialog/d_mat_lib` (32). Regression of the
        migration: a hole with magnets read from a DXF was an error (material emptied by an
        assignment: `set_empty`).
  - [x] (2026-11-30) GUI, third part: slots, magnets and holes (`sw_slot`, `sm_slot`, `sm_hole_mag`: 113).
        Widgets of the `.ui` files declared in the base pages (`TYPE_CHECKING`).
  - [x] (2026-11-30) GUI, fourth part: conductors, bars, ventilations, bores (`s_wind_cond`, `s_bar`,
        `dav_duct`, `d_bore`: 124). To see: the page of the bores does not know `BoreLSRPM` and `BoreUD`
        (`ValueError` when it opens, as in v1).
  - [x] (2026-11-30) GUI, last part (105): machine setup, notches, poles, lamination, preview,
        simulation, skew. `ty` checks all of `src/pyleecan` without error, but `_vendor` and the `ui_*`
        modules. A popup shows the error of a
        simulation which fails (only logged in v1; agreed).
- [ ] **Next session (noted 2026-12-01)**:
  - [ ] To decide first (details in the list of the previous session, Step 7, below):
    - sign of the nodal forces of `ForceTensor`, then `test_force_tensor.py` (FEMM);
    - `antiderivate` of an anti-periodic signal;
    - [x] (2026-12-01) `DataND._get_freqs` with speed and order axes: `speed / 60 * order`, its filter
      removed; time axis: `ValueError` fixed;
    - two FEMM parameter studies without any check: delete, or keep as examples;
    - `EEC_LSRPM`: finish or delete (`test_eec_lsrpm.py`).
  - [x] (2026-12-01) `tmp_path` instead of `tests/results` (126 files), temporary folder of the user: two
        runs at the same time are possible. The `__main__` blocks calling tests which need `tmp_path` are
        removed. Found: 2 tests hidden by another one of the same name (`HoleM52R`, `SlotW63`).
  - [x] (2026-12-01) `utils` and `plot` removed (asked by the maintainer): `_core/optional_module.py`,
        `scidatatool/utils/gen_name.py`, `scidatatool/plot/figure.py`, `_core/config/style.py` and
        `pyleecan_color.json`, `interfaces/elmer/utils/find_binary.py` (clear error without Elmer).
        `dict_2D` and `dict_3D`: `pyleecan.definitions`. Removed: `path_tools` (`rel_file_path` never worked;
        `resolve_wildcard_path` does the same as `abs_file_path`), `make_ndarray_equal` (not used),
        `gen_color` (it added random colors to the configuration).
  - [x] (2026-12-01) Step 7: `load_machine` in the tests (no shared fixtures: a load takes 2 to 20 ms, and the
        tests change their machine). Memory of a full run: 3.6 -> 2.4 GB (the 78 000 widgets of the GUI
        tests were kept: `tests/gui/conftest.py`). Seen once, with a full run beside:
        `test_readers_never_see_a_partial_file` warns of a `PermissionError` (file open more than 1 s).
  - [ ] To decide: `StructElmer` (3 skipped tests; runs up to `process_mesh`). Not only labels: the contacts
        (`paired_bnds` of `gen_case`) and the mesh sizes of the tests name lines (`Magnet_0_Top`,
        `Hole_0_Left`, `Tangential_Bridge`...) which the geometry does not have since v1. The contact pairs are
        to define again (from the lines shared by a magnet and the lamination, per hole type), and there is
        no reference to check the stresses. Disk test: `SlotM11(H0=0)` is refused, another way to
        define a rotor without magnets (`slot=None`?).
  - [x] (2026-12-01) Colors read when they are used (`PlotValue`, `_core/config/plot_value.py`). Left, read at
        the import: default arguments (`Surface.PATCH_COLOR`, `PATCH_EDGE`), `dict_2D`, `dict_3D`, constants
        of PyVista and of the DXF GUI.
  - [x] (2026-12-01) Tutorials: `load_machine`, `load_material`, no import of the tests, filter of the
        escape sequence removed. The migration tool converts `join(DATA_DIR, "Machine", ...)`.
  - [x] (2026-12-01) Library: the paths of the authors (`Material.path`: `C:/Users/<name>/...`, 41 files)
        are emptied (decided by the maintainer; the files of the users from v1 are still recognized).
  - [ ] `tools/exe/pyleecan.spec`: paths of v1 (`run_GUI.py`, `Data`); with the executables (Step 8).
  - [x] (2026-12-01) Step 10 (performance): objectives met (phase2_release.md). Found with the FEMM tests:
        `test_FEMM_import_dxf` (keys of `DXFImport.surf_dict`, fixed), `InputFlux` failed (4 tests of
        `test_femm_compare.py`; below).
  - [x] (2026-12-01) `InputFlux`: simulation not given to `comp_axes` (migration); slices and Excel files, which
        never worked in v1 (`B_comp.append`, `get_data(logger=)`). Fast tests (`test_input_flux.py`). Audit of
        the calls leaving out an optional container which the caller has: `get_connection_mat` without `lam` (FEMM,
        Elmer: error for a winding whose matrix is not computed yet); `set_OP_array` without `simu` in 8 tests and
        2 tutorials (the input did not get the first operating point, a warning only).
        `print_memory`: pydantic internals listed, sizes without the fields (`__sizeof__` of v1 not carried
        over): `_core/memory.py`.
  - [x] (2026-12-01) Docstrings (asked by the maintainer): all the classes, modules of functions and public methods
        have one, GUI included; it matches the signature (`tests/repository/test_docstrings.py`). FEMM wrappers
        (`femm_handler.py`) left out. (2026-12-02) The constants too (323, asked by the maintainer): a docstring on
        the line below, checked by `test_docstrings.py`. Defined but never used, deleted (maintainer):
        `IS_SYMMETRICAL` of the slots (not read in v1 either), `NAME` of `Winding`, `WindingSC`, `WindingUD`,
        `MESH_PROP_LAB`, `COL_GRAY` and `COL_LIGHT_GRAY` (`w_table_parameter_model.py`), `DEBUG`
        (`machine_plot_widget.py`).
        Found while reading the code:
    - [x] `femm_pyleecan.create_FEMM_boundary_conditions`: `R_id` not set for the yoke side of magnets without symmetry;
    - [x] `Convert.select_material_rules` calls `ConvertMC.convert_material_to_other(path_P)`, which takes
          `(is_stator, name)` (pyleecan -> Motor-CAD): the materials are skipped, logged (conversion to write);
    - [ ] pyleecan -> Motor-CAD conversion, left for later (maintainer, 2026-12-01): error without frame or shaft,
          empty dimensions (`SPMSM_020`, `SPMSM_skew`), materials not converted;
    - [x] `rect_window` (not used): `np.where` with its values swapped; `omp`: the second dictionary given is ignored;
    - [ ] not implemented (None): `jacobian`, `get_ref_point` of `RefLine3`, `RefQuad4`, `RefQuad9`, `RefTriangle6`.
  - [ ] `README.md` to update before the release (noted 2026-12-01, with Step 9): maintenance notice, installation
        (Python 3.11 to 3.14, PySide6, extras; the warning on Python 3.11 and PySide2 is wrong), new documentation in place
        of the pyleecan.org links, FEMM (5.0, Linux), ruff badge instead of black, migration from v1 (`GUIDE.md`),
        tutorials, roadmap.
  - [x] (2026-12-02) Coverage and unused code (asked by the maintainer): [coverage.md](coverage.md). 80 % of the
        lines without the `very_slow` and Elmer tests; lowest: `structural`, `loss`, `magnetics`, `electrical`.
  - [ ] To decide (coverage.md): the 37 functions never used (`VectorField.change_periodicity`,
        `DataND.compare_*_along`, `has_period`...): delete or test; a library machine for `MachineDFIM`,
        `MachineSRM`, `MachineUD` (none today); tests on the minimum list of machines (Toyota_Prius, Benchmark,
        SPMSM_015 external rotor, Railway_Traction, SynRM_001, Renault_Zoe, LSPM_001).
  - [x] (2026-12-02) Library sorted in subfolders (asked by the maintainer): machines by class (`machine/ipmsm`...),
        materials by kind (`material/lamination`, `magnet`, `conductor`, `steel`, `insulator`); `library_path`;
        the migration tool converts `join(DATA_DIR, "Machine", "X.json")` to `library_path("machine", "X.json")`.
  - [ ] Values of the configuration file of the user (`config.json`) checked when read (noted 2026-12-02): a wrong
        type or an unknown key is used without check today and fails later. Small pydantic model or type checks in
        `_core/config/config.py`, a warning and the default value. Decided with the maintainer: the defaults
        (`DEFAULT_CONFIG`), the style of the schematics (`machine/utils/schematics.py`) and the labels
        (`machine/utils/labels.py`) stay Python constants, no YAML/TOML/JSON file for them.
  - [ ] `slow` optimization tests which fail (found 2026-12-01, without FEMM): `test_binh_and_korn_bayes`,
        `test_zdt3_bayes` (vendored smoot: option `random_state` not declared). `test_binh_and_korn`, `test_zdt3`:
        fixed 2026-12-02 (`plot_pareto`).
  - [ ] **Next session (agreed 2026-12-01)**, Step 11 of [phase2_release.md](phase2_release.md):
    - [ ] decision: `test_LossFEMM_Prius` with FEMM 5.0 (proposed: 1 % with 4.2, 4 % with 5.0);
    - [x] (2026-12-02) trial of FEMM 5.0 on Linux: built from its sources in the CI job `femm` (Ubuntu, Python 3.11
      and 3.14), the short FEMM tests pass. Left: macOS;
    - [ ] trial of FEMM 5.0 on macOS, Python 3.11 to 3.13;
      (2026-12-02) `tools/femm/build_femm5_linux.sh` (asked by the maintainer), used by the CI job `femm`: to check
      on the first run of the job; macOS left (`macos_build.sh` of FEMM, 984 lines);
    - [x] (2026-12-02) short FEMM tests in the CI (job `femm`, Linux). Fixed for them: plots of one time step
      (`xticks` not set, equal limits), the 5 GUI tests count 19 files (the 3D FFT plot failed in v1) and check that
      no plot failed; `plot_pareto` (`solver=` required, data of the XOutput, colors), `test_opti_varopti`,
      `test_binh_and_korn`, `test_zdt3` pass;
    - [ ] (2026-12-02) CI femm job, Python 3.11 on Linux: Python aborts at its exit (`bool_dealloc`: refcount error of
      a C extension, PySide6 likely) after the 8 GUI FEMM tests have passed together; each of the 3 files run
      alone does not abort, nor any run on 3.14 (immortal True and False since 3.12). Found 2026-12-02: no pair of
      files aborts, only the three together; the references to True and False only grow during each test (Linux
      and Windows), so a C extension releases one too many while Python frees the objects left at its shutdown;
      freeing the Qt application at the end of the session does not change it; no known issue of PySide6 6.12,
      VTK 9.7, numpy 2.4, orjson 3.13. Contained: the tests on Python < 3.12 end with `os._exit` after pytest
      (`pytest_unconfigure`, `tests/conftest.py`). Left: free each group of objects (matplotlib, PyVista, caches)
      at the end of the session to find the extension; a GUI user on 3.11 and Linux may see the abort at exit;
    - [ ] `very_slow` FEMM tests with 5.0;
    - [x] (2026-12-02) wine and file exchange of `_FEMMHandler` (4.2 on Linux) deleted: 5.0 works there. FEMM 4.2
      outside Windows: an error giving FEMM 5.0; none installed: 5.0 (its error says how to install it);
    - [ ] option to see the window of FEMM in a simulation (`openfemm(0)`), if useful;
    - [x] (2026-12-02) slices solved together when there are fewer time steps than workers
      (`MagFEMM.solve_slices`: copies of the object and of the file of the first slice; same results,
      `tests/simulation/test_femm_parallel.py`);
    - [x] (2026-12-02) `MagFEMM` reworked (asked by the maintainer): `solve_slice` (was `comp_flux_airgap`, `MagElmer`
      too), `solve_timesteps` (was `solve_FEMM` and `solve_FEMM_parallel`: worker 0 is the open FEMM on the
      original file, the others new ones on copies), `solve_worker`, `solve_timestep`, `comp_flux_airgap` (air gap flux
      density from the solution). Fixed with it: without sliding band the drawn file was replaced by the last time
      step (rotor turned), so a reused file gave wrong results (Br 84 %, Tem 15 % apart). FEMM 5.0 opens and solves
      the files of FEMM 4.2 (checked 2026-12-02);
    - [x] (2026-12-02) commands of FEMM from pyfemm (official, asked by the maintainer): 608 of the 625 methods of
      `_FEMMHandler` were the functions of pyfemm; they come from it (rebound to each handler: pyfemm keeps one
      connection in its module). The binding of FEMM 5.0 (`FemmSession`, one object by connection) is not on PyPI,
      its module is also named `femm`, and its answers are read by `eval` (texts with `i` changed): to use when it
      is published, for `_FEMM5Handler`;
    - [x] (2026-12-02) readers of FEMM (`read_airgap_flux`, `read_mesh_solution`) in `femm_pyleecan`, `run_lua` in the
      handler of FEMM 4.2; methods of `femm_pyleecan` and `MagFEMM.get_FEMM_mesh_results` without `_FEMM` (asked by
      the maintainer); kept: `draw_FEMM` of the geometry (target of the drawing), `comp_FEMM_dict` and `FEMM_dict`
      (name of the data), `convert_dxf_with_FEMM`;
    - [ ] guide of the users: installation of FEMM 5.0 (next to 4.2: for the user only), files of FEMM 4.2, links of
          the messages of the GUI (`s_simu.py`: page of FEMM 4.2).
  - [ ] Then Steps 11 (FEMM 5.0), 12 (look-up tables).
- [ ] **Previous session (agreed 2026-11-30)**, done but `tmp_path` and the decisions:
  - [x] (2026-12-01) Full fast suite on `b50f371dc`: 6474 passed, 16 skipped.
  - [x] (2026-12-01) `Wins_cond` of BMW_i3, TESLA_S and both Stellantis: smallest diameter containing the wires
        (with their insulation); computed, not measured: 4.522, 6.307 and 2.012 mm (optimal packings of 15, 26,
        9 circles, rounded up to 1 um). Remove them from `REFUSED` in
        `tests/machine/test_machine_check.py`, add them to `CHANGED` in `tests/utils/test_user_dir.py`.
  - [x] (2026-12-01) `LSPM_001`: `p = 2` for the cage (library and `tests/data/load_gui`), same two lists; run
        `tests/plot/test_lspm.py`.
  - [x] (2026-12-01) Moves, a group of commits for each (renames alone, listed in `.git-blame-ignore-revs`, then the
        imports): `elmer` -> `interfaces/elmer`; `converter` -> `interfaces/motorcad` (both still found
        by the class lookup, `CLASS_PACKAGES` has one level of folders); `gui_option` -> ordinary
        classes in `gui/tools/units.py` (`pyleecan.gui.gui_option` is the variable of the options;
        Qt not imported by the class lookup); `simulation/dxf_import` -> `machine/dxf_import`;
        `utils/geometry.py` (intersections, arcs, surface of points; 22 files use it) ->
        `geometry/utils/plane_geometry.py` (functions of a package in its `utils`);
        `utils/labels.py` (72 files) -> `machine/utils` (new folder; `geometry`, `slot` and `_core` then
        import from `machine`: no import loop expected, it imports no class). `utils/gen_phase_list.py`
        stays in `utils` (decided: `scidatatool` uses it);
        `data/gui/pyleecan.css` -> `gui/resources` (`data/gui` removed; test that the configuration of a
        user keeps working); `tests/Results` -> `tests/results` (`.gitignore`, `_test_paths.py`,
        `conftest.py`, `CLAUDE.md`). For each one: `migration_map.json`, `build_v1_imports.py`,
        tutorials, docs. Files saved by the users not concerned (names of classes only).
  - [x] (2026-12-01) `src/pyleecan/Results`: deleted by the owner (old local results; the results are in the folder
        of the user, kept so). Remove it from `.gitignore`, `pyproject.toml`
        (`source-exclude`) and `OTHER_FOLDERS` of `tests/_test_paths.py`.
  - [ ] Then Step 7:
    - [x] (2026-12-01) skipped tests, 38 -> 24, each one with its reason. Run again: mesh conversion,
          permutation, glyph and deflection plots, `ForceTensor` on one element, `integrate_local`,
          3D mesh of `LamSlotMulti`, `MagElmer` (2, Elmer 26.1: `FEA_dict` refused the integer keys,
          regression of the migration). Deleted: 2 of the machine type (covered by
          `test_set_save_machine_type`), material edited to the library (feature removed).
          Left: FEMM (Step 11), LUT (Step 12), and the items below. No PyVista window in the
          tests (`PYVISTA_OFF_SCREEN`; an animated plot waited when its file was run alone).
    - [ ] To decide: sign of the nodal forces of `ForceTensor` (the code gives the opposite of the
          analytical values of its v1 test); then `test_force_tensor.py` (FEMM).
    - [ ] To decide: `antiderivate` of an anti-periodic signal (its first value is the integral of
          the whole half period).
    - [ ] To decide: two parameter studies without any check (`test_agsf_rag_variation.py`,
          `test_compare_rag_var.py`): delete, or keep as examples.
    - [ ] `StructElmer` (3 tests): `process_mesh` needs a `surf_type` in the names of the boundaries,
          which do not have one since the label change of v1; magnets of zero height refused
          (`SlotM11(H0=0)`).
    - [x] (2026-12-01) Warnings as errors (`filterwarnings` of `pyproject.toml`): those of `pyleecan`
          and of the tests, not those of the other libraries. 105 warnings fixed or filtered (no window,
          NaN of impossible dimensions). Figures closed after each test. Found: Excel file left
          open by the GUI, methods removed soon from pyvista, default `0` of complex fields.
    - [x] (2026-12-01) `DataND._get_freqs` with speed and order axes: `speed / 60 * order`.
    - [ ] `tmp_path` instead of `tests/results`, shared machines.
- [x] (2026-12-01) **Audits before the release** (asked and decided the same day):
  - root of `src/pyleecan`: `__init__`, `__main__`, `definitions`, `errors`, `model`, `py.typed` (public).
    Configuration in `_core/config` (`paths`, `config`, `user_files`, `loggers`), no import loop;
    `definitions` does not load matplotlib any more (0.26 -> 0.15 s); `run_gui` in `gui` (tested);
  - plots: `plot` (`style`, `figure`, colors), schematics in `machine/utils/schematics.py`; duplicates of
    scidatatool and constants which were not used removed (`init_subplot`, `MODE_COLORS`...);
  - library: `library/machine`, `library/material`, `load_machine`, `load_material`. `DATA_DIR` keeps its
    name (v1 code, `<DATA_DIR>` in files);
  - `gui/tools` -> `gui/widgets`, `gui/utils`; `scidatatool/utils/plot` -> `scidatatool/plot`;
  - [x] left: done the same day (`PlotValue`).
- [x] (2026-11-30) Type hints of the GUI (noted 2026-11-28, phase2_release.md Phase 2): first `ty`
      count on `GUI_new`, the PySide6 stubs, the `Ui_*` modules (excluded
      or typed by their generator), then package by package as Step 14.
- [ ] Validation skipping, if the kept backend is too slow (noted
      2026-11-28, Step 18 report, argument 5; phase2_release.md Phase 2
      "Performance"). Trigger: the Step 18 benchmark rerun without the
      legacy layer misses an acceptance figure (`build_geometry` at most 3
      times legacy, 37 machine files at most 2 times, electrical simulations
      at most 1.5 times). Leads, measured one by one with the benchmark:
  - `model_construct` for the objects the methods build from validated
    values (the `Segment` / `Arc` / `SurfLine` of `build_geometry`, the
    output objects of the simulations); 10 us per pydantic `Segment` in
    Phase 1, the legacy post-init still running: to measure again;
  - narrower validators of the geometry classes (complex `begin` / `end`:
    a plain type instead of the wrap validator of every field);
  - validation on assignment off for the internal classes only
    (`validate_assignment` per class), with a check at the end of the
    method building them;
  - rule: the user inputs stay validated (constructor, assignment, load,
    GUI edits); a skipped validation is listed with its reason and covered
    by a test giving the same object as the validated path.
- [ ] Every folder and module in lowercase snake_case, `tests/` included
      (noted 2026-11-29; phase2_release.md Step 3): the scope, the exceptions
      and the check are there.
- [ ] Tests refactored, single `pyproject.toml` configuration (noted
      2026-11-29; phase2_release.md Step 7). To decide: list of the markers
      kept.
- [x] (2026-11-29) Python 3.11 to 3.14 (`requires-python = ">=3.11"`):
  - dependencies: `uv lock` resolves all the groups for the four versions;
  - annotations: `from __future__ import annotations` in the 281 classes (class
    generator, `_postpone_annotations`) and the 48 functions modules naming
    classes under `TYPE_CHECKING` (the pydantic fields use runtime imports, so
    pydantic finds their types);
  - syntax: `except A, B:` without parentheses (written by `ruff format` for 3.14)
    gone with `requires-python`;
  - checks: 878 modules imported on each version; classes, cross, generator,
    methods, functions, simulation tests the same on each version (known failure
    only); GUI (653) and plots (261) on 3.11; the 37 machine files give the same
    dumps, masses, surfaces and windings on the four versions;
  - `tox.toml` replaced by `[tool.tox]` in `pyproject.toml` (`tox-uv`, locked
    dependencies): `uvx --with tox-uv tox -e 3.11`;
  - `Tests/New/test_python_versions.py`: no module evaluating such annotations;
    3 generator tests skipped before 3.14 (`Methods_new` is never imported);
  - the legacy code is not concerned (`Tests/Validation/Loss/
    test_efficiency_map.py` has a 3.14 `except`, left as is until the switch);
  - the oldest version reviewed at each release (end of life of 3.11:
    October 2027);
  - [ ] CI on Python 3.11 and 3.14: Windows and Ubuntu pass; macOS every week, on demand or with
        `[macos]` in the commit message (no runner free on 2026-11-30: never run).
