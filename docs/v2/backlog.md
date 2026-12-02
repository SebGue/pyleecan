# Backlog of v2

The tasks left before the release of v2.0.0. The plan is [phase2_release.md](phase2_release.md); what
v2 changes compared with v1.5.2 is in the [CHANGELOG](../../CHANGELOG.md). The tasks done, with the
findings and the reasons of the decisions, are in [backlog_archive.md](backlog_archive.md) (frozen on
2026-12-02) and in the git history.

A task done leaves this file: its change goes to the CHANGELOG when a user sees it.

## Decisions for the maintainer

- [ ] Sign of the nodal forces of `ForceTensor`: the code gives the opposite of the analytical values of its v1
      test; then `test_force_tensor.py` (FEMM, skipped).
- [ ] Two parameter studies without any check (`test_agsf_rag_variation.py`, `test_compare_rag_var.py`): delete, or
      keep as examples.
- [ ] `EEC_SCIM._comp_Lm_FEA`: unfinished in v1 (`NotImplementedError`): finish or delete (`EEC_LSRPM` deleted
      2026-12-02).
- [ ] `StructElmer` (3 tests skipped; runs up to `process_mesh`): the contacts (`paired_bnds` of `gen_case`) and the
      mesh sizes name lines which the geometry does not have since v1 (`Magnet_0_Top`, `Hole_0_Left`...): contact
      pairs to define again (lines shared by a magnet and the lamination, per hole type), no reference for the
      stresses. Disk test: `SlotM11(H0=0)` is refused, another way to define a rotor without magnets.
- [ ] [coverage.md](coverage.md): the 37 functions never used (`VectorField.change_periodicity`,
      `DataND.compare_*_along`, `has_period`...): delete or test (the gaps of the tests: Step 12).
- [ ] Option to see the window of FEMM during a simulation (`openfemm(0)`), if useful.

## Step 11: FEMM 5.0

- [ ] Trial on macOS (`macos_build.sh` of FEMM), Python 3.11 to 3.13. Linux: done (CI job `femm`).
- [ ] FEMM 4.2 kept until then only to check that both give the same outputs; removed for the release, with its
      handler (`femm_handler.py`, COM) and the Lua scripts.
- [ ] Benchmark v1 (FEMM 4.2) against v2 (FEMM 5.0), the time gained on use cases: air gap flux density, flux
      linkage, mesh import, look-up tables with losses (`tools/benchmark`; phase2_release.md Step 11).
- [ ] Guide of the users: installation of FEMM 5.0 (next to 4.2: for the user only), files of FEMM 4.2 (they open in
      5.0), links of the messages of the GUI (`s_simu.py`: download page of FEMM 4.2).
- [ ] Python 3.11 on Linux aborts at its exit after the 8 GUI FEMM tests run together (`bool_dealloc`: a C extension
      releases `True` or `False` once too often while the objects left are freed; not with 3.12+, nor with each test
      file alone). Contained in the tests (`os._exit` in `pytest_unconfigure`, `tests/conftest.py`). Left: free each
      group of objects (matplotlib, PyVista, caches) at the end of the session to find the extension; a GUI user on
      3.11 and Linux may see the abort when pyleecan ends.
- [ ] Binding of FEMM 5.0 (`FemmSession`, one object by connection) for `_FEMM5Handler` when it is on PyPI: its module
      is also named `femm` (as pyfemm), and its answers are read by `eval` (a text with `i` is changed).

## Step 12: tests, non-regression and validation

The tasks are in [phase2_release.md](phase2_release.md). Left for the next session (2026-12-02):

- [ ] Gaps of [coverage.md](coverage.md): loss models (`comp_loss` only run by the validation tests), machine
      types without a library machine (`MachineDFIM`, `MachineSRM`, `MachineUD`), common checks on the minimum
      list of machines (Toyota_Prius, Benchmark, SPMSM_015, Railway_Traction, SynRM_001, Renault_Zoe, LSPM_001).
- [ ] CI: the job `femm` runs all the non-regression FEMM tests of `tests/src_pyleecan` (81 tests, 4 min on
      Windows, of which about 95 s for the FEMM 4.2 variants of `test_femm_parallel`, gone at the release);
      its duration on Linux measured.
- [ ] Validation cases (`tests/validation`) listed with what they compare to; their rework and the files of
      `tests/to_check`: maintainer.
- [ ] Test modules named after the class module they test, `test_<module>[_<feature>].py` (rule checked by a
      test of `tests/conventions`, the GUI apart). About 120 files do not follow it today, for example:
      `magnetics/test_femm_*` (`test_femm_parallel` -> `test_mag_femm_parallel`, `test_femm_periodicity` ->
      `test_mag_femm_periodicity`...), `force/test_agsf_spectrum` (`test_force_mt_agsf_spectrum`?),
      `mesh/test_get_field`... (`test_mesh_mat_*`, `test_mesh_solution_*`), `scidatatool/test_fft`
      (`test_fft_functions`), `machine/test_plot_axis`, `simulation/test_varload` (`test_var_load_current`),
      `interfaces/gmsh/test_gmsh`, `test_gmsh2` (`test_gmsh_pyleecan_*`), `interfaces/femm/test_femm_versions`
      (`test_handlers`), the `*_review` files (split by module). The tests of functions (`utils/`) named after
      the function module. Renames in commits apart (`.git-blame-ignore-revs`).
- [ ] Tests of the FEMM interface gathered in `tests/src_pyleecan/interfaces/femm`, one file per module:
      `test_femm_handler.py` (today in `core/test_small_packages_review.py`: `callfemm_noeval`,
      `_read_result`; in `core/test_compare.py` and `core/test_custom_setters.py`: the handler saved and
      loaded), `test_femm5_handler.py` and `test_handlers.py` (today `test_femm_versions.py`: answers, errors,
      lost connection, commands, `find_femm5`, choice of the version), `test_femm_pyleecan.py` (readers of the
      air gap flux and of the mesh, today in `test_femm_versions.py` with a fake handler; `comp_flux_wind`,
      `comp_torque`: only through the simulations of `magnetics`). Same for `elmer`, `gmsh` (and `pyvista`,
      no test of its own).
- [ ] `tests/src_pyleecan/scidatatool` mirrors `scidatatool` (its `plot/` and `utils/` subfolders), with the
      names of the modules tested (moves and renames in commits apart):
  - `plot/`: `test_figure` (`figure.py`), `test_plot` (2D and 3D: `test_plot_2d`, `test_plot_3d`), `test_plot_octave`
    (`plot_2d`?), the animations of `test_scidatatool_review` (`test_gif`);
  - `utils/`: `test_fft` (`test_fft_functions`), `test_ndft` (`test_nudft_functions`), `test_sum_conv`
    (`test_sum_convolution`), `test_change_referential`, `test_dqh_transformation` and `_freq`,
    `test_filter_spectral_leakage`, `test_omp`, `test_set_routines`, the `rect_window` and `omp` tests of
    `test_scidatatool_review`;
  - at the root, named after the class: `test_datadual` (`test_data_dual`), `test_vectfield` (`test_vector_field`),
    `test_normalization_retrocompatibility` (`test_normalization`); the tests of the `DataND` methods
    (`test_get_data_along`, `test_axes_request`, `test_slice`, `test_period`, `test_filter`, `test_export`,
    `test_convert`) to `test_data_nd_<feature>` (or `test_requested_axis` for the requests of axes).
- [ ] Redundant or outdated tests (audit of 2026-12-02, `tests/` without `validation` and `to_check`), to delete,
      merge or give a check:
  - **Tests with nothing checked** (88, figures or a run only; GUI apart): the plots of `machine`
    (`test_winding_plot` 10, `test_plot_machine_dimensions` and `_mag` 7, `test_wind_schematics` 3,
    `test_notches_plot`, `test_plot_conductor`, `test_lspm`, `test_lsrpm_plot`, `test_machine_img`), of `slot`
    (`test_plot_schematics`, `test_slot_lsrpm_plot` 5, `test_hole_lsrpm` 3: mass, surface and volume printed
    only, `test_hole_convention` 3, `test_slot_16_plot`, `test_hole_50_plot`, `test_rounding`), of `mesh`
    (`test_plot_contour`, `test_plot_mesh`, `test_plot_meshsol` 4), of `scidatatool` (`test_plot` 4,
    `test_plot_octave`, `test_export`, `test_convert::test_noct`, `test_axes_request::test_request_sum`), `gmsh`
    (4), `import_data/test_import_gen_pwm::testDPWM`, `test_import_mesh_unv`, `machine/test_machine_review::
    test_check*` (2). The plots: one figure test per plot method (a file written, its count), the others
    deleted; the computations (`test_hole_lsrpm`): a recorded value.
  - **Same bodies** (101 groups): the `test_*_meth.py` of `slot` repeat the same tests (`comp_surface`,
    `comp_height`, `comp_angle_opening`, `build_geometry_active`...) on a `test_dict` per slot: one test per
    method parametrized on the slots (`slot/conftest.py` or a table of cases), the values kept.
    `test_hole_m52r_meth` repeats `test_hole_m52_meth` (and `test_comp_surface_r`). `core/test_small_packages_review::
    test_missing_value` and `machine/test_machine_review::test_needed`: the same test.
  - **Overlapping files**: `magnetics/test_femm_parallelization` (1 vs 2 workers: B, Tem; meshsolution 1 vs 3) is
    covered by `magnetics/test_femm_parallel` (`test_same_results`, `test_steps`, slices): merge it there;
    `magnetics/test_femm_periodicity` (6 tests, 800 lines, the same output checks copied) and
    `magnetics/test_femm_symmetry`: same feature, the copied checks in a helper; `interfaces/gmsh/test_gmsh` and
    `test_gmsh2` (no check, 4 machines); `magnetics/test_plot_contour` (FEMM) and `mesh/test_plot_contour`;
    `core/test_save_load_array`, `core/test_copy` (`test_copy_out`, docstring "the compare method") next to
    `test_save_load` and `test_every_class`; the `*_review.py` files (written during the switch, one per package):
    their tests to the file of the module they test.
  - **Outdated**: `slot/test_plot_schematics::test_slotCirc_old` ("old H0 definition" of v1);
    `magnetics/test_lsrpm_simulation` (skipped: unfinished in v1) and `structural/test_struct_elmer` (3 skipped):
    finish or delete; 36 tests return a value (pattern of v1 to call them from `__main__`, a
    `PytestReturnNotNoneWarning` each): the `return` and the `if __name__ == "__main__"` blocks deleted;
    `TODO`s left in the tests (`test_get_data_along` 2 discrepancies, `test_slice` `'X<2'` error,
    `test_import_mesh_unv` mixed elements, `test_lam_slot_wind_meth` assert commented, `test_elmer_result_load_data`,
    `test_struct_elmer`): solved or turned into tasks.

## Step 13: look-up tables

The tasks are in [phase2_release.md](phase2_release.md) (`LUTdqGrid`, MTPA, skipped LUT tests, tutorials, loss
names of `LossFEA` and of the look-up tables, tolerance of `test_LossFEMM_Prius` with FEMM 5.0).

## Bugs and small fixes

- [ ] `test_LossFEA_SPMSM` (`very_slow`, FEMM) fails, before the rework of `MagFEMM` too: cause to find.
- [ ] Bayesian optimization tests (`test_binh_and_korn_bayes`, `test_zdt3_bayes`): option `random_state` not declared
      (vendored smoot and installed smt).
- [ ] `Machine.check` refuses 14 of the 37 machines of the library (never ran in v1 for most of them): machine or check
      to review (`REFUSED` in `tests/src_pyleecan/machine/test_machine_check.py`).
- [ ] GUI: the bore page does not know `BoreLSRPM` and `BoreUD` (`ValueError` when it opens, as in v1).
- [ ] GUI: `WGuiOption.change_matlib_dir` calls `DMatLib.load_mat_ref` and `add_machine_mat`, which do not exist (v1
      too).
- [ ] GUI: `PWSlotUD` and `PHoleMUD` (shape from a file, no field) edit the object of the machine, not a draft.
- [ ] GUI tests with random values (`uniform`): an impossible geometry now and then (`test_pw_slot16`, `IndexError`
      of `SlotW16._comp_point_coordinate`): fixed values.
- [ ] `Pyleecan.log` grows without limit (84 MB seen): rotation.
- [ ] Values of the configuration file of the user (`config.json`) checked when read: a wrong type or an unknown key
      is used without check and fails later (small pydantic model or type checks in `_core/config/config.py`, a
      warning and the default value). The defaults, the style of the schematics and the labels stay Python
      constants (decided 2026-12-02).
- [ ] Not implemented (None): `jacobian`, `get_ref_point` of `RefLine3`, `RefQuad4`, `RefQuad9`, `RefTriangle6`.
- [ ] Constants given as keyword-only defaults by the old generator (`Arc.discretize(MAXSEG_default=5)`...): class
      or module constants.
- [ ] pyleecan -> Motor-CAD conversion (left for later, 2026-12-01): error without frame or shaft, empty dimensions
      (`SPMSM_020`, `SPMSM_skew`), materials not converted (`Convert.select_material_rules` skips them).

## Release

- [ ] `README.md`: maintenance notice, installation (Python 3.11 to 3.14, PySide6, extras; the warning on Python 3.11
      and PySide2 is wrong), new documentation in place of the pyleecan.org links, FEMM 5.0 (Linux), ruff badge
      instead of black, migration from v1 (`GUIDE.md`), tutorials, roadmap.
- [ ] Tutorials rewritten for v2 (outdated, written for v1; the webinar notebooks use classes removed in v1 already).
- [ ] User documentation and release note, with the public imports; say that a file with a function given by its
      source runs it when it is loaded (as in v1).
- [ ] Migration tool published with the package (uvx path of the README); it could also remove `field=-1` in a
      constructor (same default) and report `field=None` in a required field.
- [ ] Tag `v2-before-switch` and branch `legacy` published on the main repository (pushed to the fork on 2026-11-30).
- [ ] Executables for Windows, Ubuntu and macOS (phase2_release.md Step 8): `uv sync --frozen`, then PyInstaller with a
      rewritten `tools/exe/pyleecan.spec` (paths of v1: `run_GUI.py`, `Data`; the library and `v1_imports.json` in
      its data), one build per system (a CI job each); installer format per system (Inno Setup is Windows only),
      code signing (macOS), FEMM 5.0, gmsh and PyVista binaries.
- [ ] CI on macOS never run: the weekly run only happens on the default branch of the repository; run it once by hand
      (`workflow_dispatch`, or `[macos]` in a commit message).
