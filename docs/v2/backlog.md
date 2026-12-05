# Backlog of v2

The tasks left before the release of v2.0.0. The plan is [phase2_release.md](phase2_release.md); what
v2 changes compared with v1.5.2 is in the [CHANGELOG](../../CHANGELOG.md). The tasks done, with the
findings and the reasons of the decisions, are in [backlog_archive.md](backlog_archive.md) (frozen on
2026-12-02) and in the git history.

A task done leaves this file: its change goes to the CHANGELOG when a user sees it.

## Decisions for the maintainer

- [ ] Sign of the nodal forces of `ForceTensor`: the code gives the opposite of the analytical values of its v1
      test; then `test_force_tensor.py` (FEMM, skipped).
- [ ] `StressElmer` (the former `StructElmer`; 3 tests skipped; runs up to `process_mesh`): the contacts (`paired_bnds` of `gen_case`) and the
      mesh sizes name lines which the geometry does not have since v1 (`Magnet_0_Top`, `Hole_0_Left`...): contact
      pairs to define again (lines shared by a magnet and the lamination, per hole type), no reference for the
      stresses. Disk test: `SlotM11(H0=0)` is refused, another way to define a rotor without magnets.
- [ ] Results of the solve of `EEC_SCIM` (`I1`, `I2`, `U1`, `U2`, `If`, `Im`): kept as fields of the circuit
      (audit of the None, D, 2026-12-05). `output.elec.eec` is the solved circuit at the operating point, and
      `OutElec` already gets `Id`/`Iq`/`Ud`/`Uq`/`Ir`; moving them would add fields to `OutElec` for the SCIM
      only (or an `OutInternal` child) and change the files of the circuit. To decide if `OutElec` should hold
      every result of the solve.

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
      Windows, of which about 95 s for the FEMM 4.2 variants of `test_mag_femm_parallel`, gone at the release);
      its duration on Linux measured.
- [ ] Validation cases (`tests/validation`) listed with what they compare to; their rework and the files of
      `tests/to_check`: maintainer.
- [ ] Test modules named after the module they test, `test_<module>[_<feature>].py`
      (`tests/conventions/test_test_names.py`; 87 renamed, 2026-12-02). Left, in `TO_RENAME` of the test: the
      tests over several modules, to split or rename: `core` (12: `test_every_class`, `test_save_load`,
      `test_compare`, `test_copy`, `test_library`...), the `*_review` files (`core/test_small_packages_review`,
      `geometry/test_geometry_review`, `motorcad/test_converter_review`: their tests to the file of the module, as
      done for `scidatatool` and `femm`), `machine` (`test_containers`, `test_lam_meth`, `test_lsrpm_plot`,
      `test_plot_axis`, `test_resistance_inductance`, `test_wind_schematics`), `slot` (`test_implicit_none_returns`,
      `test_plot_schematics`, `test_rounding`), `vendor/test_vendor`. The GUI tests apart (their own layout).
- [ ] Tests of the interfaces, one file per module (done for `femm`: `test_femm_handler`, `test_femm5_handler`,
      `test_handlers`, `test_femm_pyleecan`): `elmer`, `gmsh`, `pyvista` (no test of its own). `femm_pyleecan`:
      `comp_flux_wind`, `comp_torque` and the drawing are only run by the simulations of `magnetics` (FEMM).
- [ ] Redundant or outdated tests (audit of 2026-12-02, `tests/` without `validation` and `to_check`), to delete,
      merge or give a check:
  - **Tests with nothing checked** (88, figures or a run only; GUI apart): the plots of `machine`
    (`test_winding_plot` 10, `test_schematics_machine_dimensions` and `_mag` 7, `test_wind_schematics` 3,
    `test_notch_even_dist_plot`, `test_conductor_plot_schematics`, `test_machine_lspm`, `test_lsrpm_plot`, `test_machine_img`), of `slot`
    (`test_plot_schematics`, `test_slot_lsrpm_plot` 5, `test_hole_lsrpm` 3: mass, surface and volume printed
    only, `test_hole_convention` 3, `test_slot_16_plot`, `test_hole_50_plot`, `test_rounding`), of `mesh`
    (`test_mesh_solution_plot_contour`, `_plot_mesh`, `_plot` 4), of `scidatatool`
    (`plot/test_plot_2d_octave`, `test_data_nd_export`, `utils/test_conversions::test_noct`,
    `test_data_nd_axes_request::test_request_sum`), `gmsh` (4), `import_data/test_import_gen_pwm::testDPWM`, `test_import_mesh_unv`, `machine/test_machine_review::
    test_check*` (2). The plots: one figure test per plot method (a file written, its count), the others
    deleted; the computations (`test_hole_lsrpm`): a recorded value.
  - **Same bodies** (101 groups): the `test_*_meth.py` of `slot` repeat the same tests (`comp_surface`,
    `comp_height`, `comp_angle_opening`, `build_geometry_active`...) on a `test_dict` per slot: one test per
    method parametrized on the slots (`slot/conftest.py` or a table of cases), the values kept.
    `test_hole_m52r_meth` repeats `test_hole_m52_meth` (and `test_comp_surface_r`).   - **Overlapping files**: `magnetics/test_mag_femm_parallelization` (1 vs 2 workers: B, Tem; meshsolution 1 vs 3) is
    covered by `magnetics/test_mag_femm_parallel` (`test_same_results`, `test_steps`, slices): merge it there;
    `magnetics/test_mag_femm_periodicity` (6 tests, 800 lines, the same output checks copied) and
    `magnetics/test_mag_femm_symmetry`: same feature, the copied checks in a helper; `interfaces/gmsh/test_gmsh_pyleecan_3d` and
    `_2d` (no check, 4 machines); `magnetics/test_mag_femm_plot_contour` and `mesh/test_mesh_solution_plot_contour`;
    `core/test_save_load_array`, `core/test_copy` (`test_copy_out`, docstring "the compare method") next to
    `test_save_load` and `test_every_class`; the `*_review.py` files (written during the switch, one per package):
    their tests to the file of the module they test.
  - **Outdated**: `slot/test_plot_schematics::test_slotCirc_old` ("old H0 definition" of v1);
    `magnetics/test_mag_femm_lsrpm` (skipped: unfinished in v1) and `mechanics/test_stress_elmer` (3 skipped):
    finish or delete; 36 tests return a value (pattern of v1 to call them from `__main__`, a
    `PytestReturnNotNoneWarning` each): the `return` and the `if __name__ == "__main__"` blocks deleted;
    `TODO`s left in the tests (`test_get_data_along` 2 discrepancies, `test_slice` `'X<2'` error,
    `test_import_mesh_unv` mixed elements, `test_lam_slot_wind_meth` assert commented, `test_elmer_result_load_data`,
    `test_struct_elmer`): solved or turned into tasks.

## Step 13: look-up tables

The tasks are in [phase2_release.md](phase2_release.md) (MTPA, skipped LUT tests, tutorials, loss
names of `LossFEA` and of the look-up tables, tolerance of `test_LossFEMM_Prius` with FEMM 5.0, losses split
between the electrical, magnetic and mechanical models).

Rework of the look-up tables, before the release (maintainer, 2026-12-02):

- **SciDataTool interpolation in a normalization** (maintainer, 2026-12-04): `get_along("time->angle_elec=axis_data")`
  interpolating at values given in the normalization (today the range of `axis_data` is checked in SI, and
  `interp1d` extrapolates linearly between the last sample and the end of the period instead of wrapping it). To
  generalize what `MagLUT` does by hand (`_time_ratio`, `_interp_periodic`: the times of another simulation at the
  same electrical angles, interpolated periodically on one period), then use it in `MagLUT`.
- **Tests of `type_torque` and `solution_list`** (maintainer, 2026-12-04, written, not tested yet: Step 13 of
  [phase2_release.md](phase2_release.md)). `type_torque`: "MST" (default) the torque of `OutMag.comp_torque_MT`
  for every model, "model" the one of the solver (FEMM block integral 22, Elmer), `MagLUT` refuses "model".
  `solution_list` (`MagFEMM`: `FEMMSolutionLabel`; `MagElmer`: `ElmerSolutionLabel`): a label refused
  at construction and on assignment, the default `["B", "A_z^{element}"]`, each kind of FEMM label in the mesh
  solution (vector B, H, `\mu` with its x and y; scalar `w_{mag}`, `A_z^{element}`; nodal `A_z`), the energy density
  (FEMM 5.0), only the labels asked kept over the workers, `MagLUT` interpolating every solution of its table, the
  ForceTensor message without H or `\mu`. Then the FEMM tests with absolute torques (`type_torque="model"` or new
  values: `test_use_case_lut_dq`, `test_var_load_current*`).
- **`Tem_av` of the electrical model from the dq currents and flux** (maintainer, 2026-12-04): today
  `Electrical.comp_power` takes it from the power balance (`(Pem_av - Pj_losses) / omega`, R I² of the equivalent
  circuit). To compute instead from the dq currents and flux linkages (`qs p (Phid Iq - Phiq Id)`), and to store
  the synchronous and reluctant components given by `EEC_PMSM.comp_torque_sync_rel` (new fields of `OutElec`).
  Linked to the removal of `OutElec.Pj_losses` (the Joule losses by `LossModelJoule` of `Electrical.loss_dict`).

- **MTPA by optimization** (maintainer, 2026-12-05): `LUTdq.comp_MTPA` searches a grid refined around the best
  point. Bug found: below full load the torque asked is computed again on each refined grid (the maximum of the
  zoomed grid, smaller), so the point gives 7 to 10 % less torque than asked (Prius table: 175.3 N.m for 187.8 asked
  at 500 rpm, load rate 0.5; linear table: 127.3 for 137.2); at full load near the voltage limit the refinement can
  leave the optimum (157.9 for 160.0 N.m at 8000 rpm). Prototype (`scipy.optimize.minimize`, SLSQP from the best
  point of a 10 x 10 grid): maximum torque within the current and voltage limits, then the lowest current giving
  the torque of the load rate within the voltage limit; the torque asked reached, the limits met, 2 to 50 ms a
  point. To decide: the interpolation of the flux linkages (linear as `LUTdq.interp`: the same values as today,
  gradients by finite differences, 10 to 30 ms; a spline: smooth, exact gradients, 2 to 10 ms, but up to 2.7 %
  more torque than the linear one on a 3 x 3 table, and SLSQP reports a failure at 6000 rpm though its point is
  feasible), the objective (torque, output power or efficiency with the losses of the table), a check of the
  result (constraints) in place of `success`.
- **Temperatures of the magnetic losses** (2026-12-04, to confirm with the maintainer): `Magnetics.comp_losses`
  gives the loss models the temperature of the magnets (`T_mag`) for the rotor, and the one of the windings of the
  electrical model (`simu.elec.Tsta`, 20 degrees Celsius without it) for the stator (proximity losses). The loss
  models take `Tsta` and `Trot` in place of the `Loss` object (they only read its temperatures; the checks of
  `is_get_meshsolution` removed: `Output.get_frame_meshsolution` checks the mesh solution).

## Steps 9, 14, 15: documentation, use cases, mechanical model

The tasks are in [phase2_release.md](phase2_release.md) (proposals of the maintainer, 2026-12-02). Decided: Sphinx
(`autosummary`, `napoleon`, PyData theme, MyST optional), marimo, use cases as callable Python objects on generic
classes shipped with the package, Step 15 before the release.

- [ ] Sphinx pages to bring in line with the README (2026-12-05, left for later by the maintainer):
      `developer/setup.md` (clone URL "to be defined", setup per system, VS Code, ruff format exclusions now in
      `pyproject.toml`, ty only), `developer/new_class.md` (outdated; order of the methods: special, public, then private), the docstring convention (Attributes section
      only, units last).
- [ ] README: a short presentation and summary of the main use cases and features of pyleecan 2 (the section
      "Origin and Current Status of the Project" of v1 was removed by the maintainer, 2026-12-05), once the use
      cases (Step 14) and the documentation (Step 9) are done.

## Step 16: unused code

Each item deleted, or wired and tested when it is a feature to keep (Step 16 of the plan). Found by the audit of
the fields accepting None (2026-12-05) and before.

- [ ] [coverage.md](coverage.md): the 37 functions never used (`VectorField.change_periodicity`,
      `DataND.compare_*_along`, `has_period`...): delete or test (the gaps of the tests: Step 12).
- [ ] Fields never computed nor read: `OutElec.Arms`, `OutElec.Erms`, `OutLossModel.loss_data`,
      `DataKeeper.physic`.
- [ ] Fields read but never computed: `OutGeoLam.per_t`, `OutGeoLam.is_antiper_t` (one reading each),
      `OutLossModel.loss_model` (never set by the loss models).
- [ ] Parameters never applied: `MagElmer.rotor_dxf` and `stator_dxf` (only `MagFEMM` passes its own on);
      `VarSimu.post_keeper_postproc_list` passed to the generated simulations but applied nowhere found (a bug if it
      is a feature: its post-processings never run).
- [ ] Two parameter studies without any check (`test_agsf_rag_variation.py`, `test_compare_rag_var.py`): delete, or
      keep as examples.
- [ ] `EEC_SCIM._comp_Lm_FEA`: unfinished in v1 (`NotImplementedError`): finish or delete (`EEC_LSRPM` deleted
      2026-12-02).
- [ ] Not implemented (None): `jacobian`, `get_ref_point` of `RefLine3`, `RefQuad4`, `RefQuad9`, `RefTriangle6`.

## Step 17: variables possibly unbound

ty `possibly-unresolved-reference` (Step 17 of the plan): remove the package from `[[tool.ty.overrides]]` of
`pyproject.toml` once clean; a test for each bug found. Cases on 2026-12-05 (819; clean: `_core`, `geometry`,
`mechanics`, `post`, `use_case`):

- [ ] `slot` (314, mostly `if` / `elif` chains of the geometry: `hole_m61.py`, `slot_w30.py`)
- [ ] `scidatatool` (154)
- [ ] `output` (149)
- [ ] `interfaces` (33), `simulation` (31), `mesh` (31)
- [ ] `loss` (24), `gui` (24), `machine` (22), `import_data` (18)
- [ ] `magnetics` (9), `optimization` (5), `force` (2), `electrical` (2), `material` (1)

## Bugs and small fixes

- [ ] Summaries of functions and methods over several lines (456, mostly of v1; PEP 257: one line, the details in a
      paragraph after it): the classes are checked (`test_docstrings.py`), the functions to rewrite by hand, then the
      same check.
- [ ] FEMM tests failing since the magnetic models of the tables (`c824eafba`, `MagFEMM.solution_list` by default
      `["B", "A_z^{element}"]`): `test_mag_femm_meshsolution_plots.py` (slotless, Prius: plot of `\mu`),
      `test_mag_femm_plot_contour.py` (two tests), the GUI test `test_s_simu.py::TestSSimu::test_simu` (plot of
      `A_z`: one result file missing); the tests ask for the solutions they plot, or the default list changes.
      (`test_mag_lut.py::test_losses`: `MagLUT.run` did not compute the losses of `loss_dict` since they moved to
      `Magnetics.run`, fixed 2026-12-05.)
- [ ] FEMM test `test_lamination_comp_mmf_dir.py::test_mmf_dir[param_dict1]` failing in the CI (job `femm`, FEMM 5.0
      on Linux, already at `575cb9d08`): the angle of the MMF is the opposite of the expected one (-809.4 against
      811.65): the sign convention of the case, or of FEMM 5.0, to check.

- [ ] `SlotW11.plot_schematics()` fails on the slot of `Toyota_Prius` (`H1 = 0`: arc of null radius,
      `RadiusArc1Error`); other slots with a null dimension to check.
- [ ] `machine.check()` accepts a slot wider than the slot pitch (`SlotW11.W1 = 0.1` on `Toyota_Prius`): the
      checks of a slot compare its own dimensions only; a check against the lamination to add (all slots).
- [ ] `tests/validation`: values computed or expected but never compared (21 unused variables, ruff F841 off there,
      2026-12-05): `test_femm_jaguar_i_pace` (`exp_power_dict_t`), `test_force_tensor` (8), `test_femm_loss_spmsm_18s16p`
      (3), `test_femm_loss_pmsm_prius` (2)...: compare them (FEMM, long runs), then remove the exception.
- [ ] `MagElmer`: the phases D to F (more than 3 phases) get body forces 8 to 13, which are never written (only A to
      C): an error of Elmer (v1 too).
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
- [ ] Values of the configuration file of the user (`config.json`) checked when read: a wrong type or an unknown key
      is used without check and fails later (small pydantic model or type checks in `_core/config/config.py`, a
      warning and the default value). The defaults, the style of the schematics and the labels stay Python
      constants (decided 2026-12-02).
- [ ] Constants given as keyword-only defaults by the old generator (`Arc.discretize(MAXSEG_default=5)`...): class
      or module constants.
- [ ] pyleecan -> Motor-CAD conversion (left for later, 2026-12-01): error without frame or shaft, empty dimensions
      (`SPMSM_020`, `SPMSM_skew`), materials not converted (`Convert.select_material_rules` skips them).

## Conventions and standards

Suggested on 2026-12-05 after the review of the conventions (lint rules widened, extras, minimum versions).

- [ ] `BLE001` in the GUI (114 `except Exception`, exempted in `pyproject.toml`: the GUI shows the error of any
      computation): the handlers which only show "?" or swallow the error could name the exceptions expected.

Second review (2026-12-05), counts without `_vendor` and the `ui_*` modules:

- [ ] Hygiene: `RUF100` (62 `noqa` without effect), numpy sections of the docstrings (`D407`, `D409` to `D412`,
      `D414`: about 300, read by napoleon), `D104` (103 `__init__.py` without docstring), `RUF059` (98 unpacked
      variables unused), `W605` (2 escapes of a test regex).
- [ ] `ruff format` of `tests`, `tools`, `tutorials`, `docs` (198 of 474 test files not formatted; the CI checks
      `src/pyleecan` only): one commit in `.git-blame-ignore-revs`, then checked by the CI.
- [ ] CI: `permissions: contents: read` in `tests.yml` (default token rights today), actions pinned by SHA (updated by
      Dependabot), `zizmor` (workflow audit) in the lint job.
- [ ] Sphinx: `intersphinx` (numpy, scipy, pydantic, matplotlib), `nitpicky` (cross-references not found are silent
      today), a `linkcheck` job.
- [ ] Type hints before the release: 1355 parameters and 868 return types missing in `src` (ruff `ANN`); target: the
      public API fully typed (`tests/data/public_api.txt` shows the types).
- [ ] Tests: `pytest-xdist` (parallel runs), `xfail_strict = true`, branch coverage.
- [ ] 103 `TODO` comments in 43 modules of the package, linked to no task: each one done, a backlog task, or deleted.
- [ ] Spelling checked (`typos` or `codespell` in pre-commit), `.gitattributes` cleaned (`export-ignore` of v1,
      unused by `uv_build`; `* text=auto`).
- Style rules not planned (low value, many changes): `SIM` (679), `RET` (507), `C4` (561), `ARG` (748 unused
  arguments, mostly interface methods: Step 16 may use them), `G003`/`G004` (54 log messages built before the call),
  `NPY002` (6 legacy `np.random`), `PT` (236, of which 129 `assert a and b`).
- Lint rules not planned: `PTH` (pathlib, 1100, churn without bugs), complexity (`PLR09xx`), `E501` (the formatter
  handles the code; long docstrings), `ERA001` (1871 blocks of commented code: removed package by package with the
  cleanup of Steps 16 and 17).

## Release

- [ ] `README.md`: maintenance notice, installation (Python 3.11 to 3.14, PySide6, extras; the warning on Python 3.11
      and PySide2 is wrong), new documentation in place of the pyleecan.org links, FEMM 5.0 (Linux), ruff badge
      instead of black, migration from v1 (`GUIDE.md`), tutorials, roadmap.
- [ ] Benchmark of v2 against v1 before the release (2026-12-05), to check the claims of the CHANGELOG
      (Performance): the real speed gains and the memory, on named cases kept in `tools/benchmark` so that they
      can be run again.
      - Speed of whole use cases, not only the overhead of pyleecan (imports, objects, files): a FEMM simulation of
        the Toyota Prius with losses, a look-up table and its MTPA, a sweep of operating points; v1 with FEMM 4.2,
        v2 with FEMM 4.2 then 5.0, so that the gain of the rewrite and the one of FEMM 5.0 are told apart.
      - Memory of the same cases: peak of the process (RSS) and of Python (`tracemalloc`), imports included; the
        451 MB / 1045 MB of the CHANGELOG name no simulation.
      - The gain of `_core/fast_fields.py` (second implementation of the checks of pydantic) on a real workflow (an
        optimization creating thousands of machines, the GUI): kept if it matters there, else removed.
      - Same computer, medians of several runs, versions of the libraries recorded; the CHANGELOG table and text
        updated with the results.
- [ ] Release workflow ready (`.github/workflows/release.yml`, 2026-12-05); left to the maintainer, once
      (`docs/developer/release.md`): the trusted publisher of `pyleecan` on PyPI (workflow `release.yml`,
      environment `pypi`), the environment `pypi` on GitHub, the repository enabled on Zenodo; a first pre-release
      tag (`v2.0.0a1`) to try the workflow; the private reports of vulnerabilities enabled (Settings, Security:
      `SECURITY.md` points to them).
- [ ] `CITATION.cff` (written 2026-12-05): the authors (today "Pyleecan Developers") with their ORCID, and the DOI of the
      reference article (Bonneel et al., ICEM 2020, from the v1 tutorial), to ask the maintainer.
- [ ] Tutorials rewritten for v2 (outdated, written for v1; the webinar notebooks use classes removed in v1 already).
- [ ] User documentation and release note, with the public imports; say that a file with a function given by its
      source runs it when it is loaded (as in v1).
- [ ] Migration tool published with the package (uvx path of the README); it could also remove `field=-1` in a
      constructor (same default) and report `field=None` in a required field.
- [ ] Tag `v2-before-switch` and branch `legacy` published on the main repository (pushed to the fork on 2026-11-30).
- [ ] Executables for Windows, Ubuntu and macOS (phase2_release.md Step 8): `uv sync --frozen`, then PyInstaller with a
      rewritten `tools/exe/pyleecan.spec` (paths of v1: `run_GUI.py`, `Data`; the library and `v1_imports.json` in
      its data), one build per system (a CI job each); installer format per system (Inno Setup is Windows only),
      code signing (macOS), FEMM 5.0, gmsh and PyVista binaries. Not built with `-OO` (PyInstaller
      `optimize=2`): it deletes the docstrings, and the field descriptions (GUI help texts) are read from the
      Attributes sections of the class docstrings. Test: the built application has
      `SlotW11.model_fields["W0"].description`.
- [ ] CI on macOS never run: the weekly run only happens on the default branch of the repository; run it once by hand
      (`workflow_dispatch`, or `[macos]` in a commit message).
