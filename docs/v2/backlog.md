# Backlog of v2

The tasks left before the release of v2.0.0. The plan is [phase2_release.md](phase2_release.md); what
v2 changes compared with v1.5.2 is in the [CHANGELOG](../../CHANGELOG.md). The tasks done, with the
findings and the reasons of the decisions, are in [backlog_archive.md](backlog_archive.md) (frozen on
2026-12-02) and in the git history.

A task done leaves this file: its change goes to the CHANGELOG when a user sees it.

## Decisions for the maintainer

- [ ] `test_LossFEMM_Prius` with FEMM 5.0: tolerance (proposed: 1 % with FEMM 4.2, 4 % with 5.0; other meshes).
- [ ] Sign of the nodal forces of `ForceTensor`: the code gives the opposite of the analytical values of its v1
      test; then `test_force_tensor.py` (FEMM, skipped).
- [ ] `antiderivate` of an anti-periodic signal: its first value is the integral of the whole half period.
- [ ] Two parameter studies without any check (`test_agsf_rag_variation.py`, `test_compare_rag_var.py`): delete, or
      keep as examples.
- [ ] `EEC_LSRPM.comp_parameters`, `EEC_SCIM._comp_Lm_FEA`: unfinished in v1 (`NotImplementedError`): finish or
      delete (`test_eec_lsrpm.py`, skipped).
- [ ] `StructElmer` (3 tests skipped; runs up to `process_mesh`): the contacts (`paired_bnds` of `gen_case`) and the
      mesh sizes name lines which the geometry does not have since v1 (`Magnet_0_Top`, `Hole_0_Left`...): contact
      pairs to define again (lines shared by a magnet and the lamination, per hole type), no reference for the
      stresses. Disk test: `SlotM11(H0=0)` is refused, another way to define a rotor without magnets.
- [ ] Loss names: `LossFEA.run` and `VarSimu.get_loss_datakeeper` use `"stator joule"`, `"rotor magnets"`...,
      `LUTdq.interp_Ploss_dqh` and `ElecLUTdq.run` use `"joule"`, `"magnets"`...: to align (with Step 12).
- [ ] [coverage.md](coverage.md): the 37 functions never used (`VectorField.change_periodicity`,
      `DataND.compare_*_along`, `has_period`...): delete or test; a library machine for `MachineDFIM`,
      `MachineSRM`, `MachineUD` (none today); common tests on the minimum list of machines (Toyota_Prius,
      Benchmark, SPMSM_015 external rotor, Railway_Traction, SynRM_001, Renault_Zoe, LSPM_001).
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

## Step 12: look-up tables

The tasks are in [phase2_release.md](phase2_release.md) (`LUTdqGrid`, MTPA, skipped LUT tests, tutorials).

## Bugs and small fixes

- [ ] `test_LossFEA_SPMSM` (`very_slow`, FEMM) fails, before the rework of `MagFEMM` too: cause to find.
- [ ] Bayesian optimization tests (`test_binh_and_korn_bayes`, `test_zdt3_bayes`): option `random_state` not declared
      (vendored smoot and installed smt).
- [ ] `Machine.check` refuses 14 of the 37 machines of the library (never ran in v1 for most of them): machine or check
      to review (`REFUSED` in `tests/machine/test_machine_check.py`).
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
