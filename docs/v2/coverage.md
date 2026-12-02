# Coverage and unused code (2026-12-02)

Measured on `03d12abe8`, Windows, Python 3.14, FEMM 5.0: every test but the `very_slow` and Elmer ones
(7902 passed; the 2 Bayesian optimization tests fail, backlog). `_vendor`, `gui/resources` and the
`ui_*` modules are left out. To run it again:

```
uv run pytest -m "not very_slow and not elmer" --cov=pyleecan --cov-report=html
```

## Lines run by the tests: 80 % (45 610 of 57 174)

| Package | Covered | Lines |
|---|---:|---:|
| `structural` | 15 % | 529 |
| `loss` | 40 % | 1 367 |
| `interfaces/elmer` | 48 % | 286 |
| `magnetics` | 51 % | 1 233 |
| `electrical` | 53 % | 1 160 |
| `interfaces/motorcad` | 56 % | 1 911 |
| `output` | 64 % | 1 605 |
| `interfaces/femm` | 64 % | 2 532 |
| `optimization` | 68 % | 748 |
| `scidatatool` | 68 % | 5 654 |
| `interfaces/pyvista` | 71 % | 65 |
| `force` | 76 % | 264 |
| `material` | 76 % | 327 |
| `import_data` | 78 % | 645 |
| `post` | 78 % | 102 |
| `simulation` | 80 % | 1 944 |
| `mesh` | 82 % | 1 617 |
| `gui` | 83 % | 9 598 |
| `machine` | 85 % | 5 882 |
| `_core` | 92 % | 2 612 |
| `geometry` | 93 % | 1 492 |
| `interfaces/gmsh` | 94 % | 739 |
| `slot` | 95 % | 14 829 |

Why the lowest ones are low:

- `structural`, `interfaces/elmer`, `magnetics` (`MagElmer.solve_FEA`, 371 lines): Elmer is not on the
  computer of the measure, and `StructElmer` is skipped (labels of v1, backlog).
- `loss`: the `comp_loss` of the loss models (Bertotti, Steinmetz, magnets, proximity, Joule) only run in
  `very_slow` FEMM tests.
- `electrical`: `ElecLUTdq` (`run`, `solve_MTPA`, `solve_power`: 313 lines), skipped until Step 13.
- `interfaces/motorcad`: conversion pyleecan -> Motor-CAD (`convert_*_to_P`), left for later.
- `interfaces/femm`: 88 wrappers of pyfemm never called (whole FEMM API, `femm_handler.py`).
- `scidatatool`: `VectorField.get_*_along` (4 functions, 347 lines), animations, comparisons.

Functions never run by the tests but used by the package or the tutorials: 925, of which 558 in
`interfaces` (FEMM wrappers mostly) and 96 in `gui`.

## Machine types

Coverage of the machine classes and the library machines of each type (how many test and
tutorial files name them):

| Class | Coverage | Library machines (uses) |
|---|---:|---|
| `MachineIPMSM` | 85 % | Toyota_Prius (74), LSRPM_001 (5), BMW_i3 (3), Slotless_CEFC (3), Toyota_Prius_loss (3), 8 others (2 or less), IPMSM_B (0) |
| `MachineSIPMSM` | 79 % | Benchmark (15), SPMSM_001 (8), SPMSM_015 (7, external rotor), SPMSM_003 (5), Protean_InWheel (3, external rotor), 7 others |
| `MachineSCIM` | 78 % | Railway_Traction (18), AUDI_eTron (6), SCIM_006 (6), SCIM_5kw_Zaheer (3), 3 others, SCIM_5kw_Zaheer_no_skew (0) |
| `MachineWRSM` | 80 % | Renault_Zoe (3) |
| `MachineSyRM` | 55 % | SynRM_001 (7) |
| `MachineLSPM` | 50 % | LSPM_001 (4) |
| `MachineUD` | 55 % | none (built in 11 tests) |
| `MachineSRM` | 40 % | none (built in 1 test) |
| `MachineDFIM` | 36 % | none (built in 26 tests, but not simulated) |

No type is untested, but `MachineDFIM`, `MachineSRM` and `MachineUD` have no machine in the
library, and `MachineSRM` is built by one test only. `LamHoleNS` (non-salient holes, 18 %) has no
machine either. Library machines never named by a test: `IPMSM_B`, `SCIM_5kw_Zaheer_no_skew`.

### Minimum list of machines to test

The most used machine of each type, and an external rotor:

| Type | Machine | Why |
|---|---|---|
| `MachineIPMSM` | Toyota_Prius | reference of most simulations (HoleM50, SlotW11) |
| `MachineSIPMSM` | Benchmark | surface magnets, inner rotor (SlotM11, SlotW22) |
| `MachineSIPMSM`, external rotor | SPMSM_015 | most used external rotor (SlotM11, SlotW23) |
| `MachineSCIM` | Railway_Traction | squirrel cage, ventilation ducts |
| `MachineSyRM` | SynRM_001 | holes without magnets (HoleM54) |
| `MachineWRSM` | Renault_Zoe | wound rotor (SlotW60) |
| `MachineLSPM` | LSPM_001 | cage and magnets |

To add for the 3 types without a library machine: a `MachineDFIM`, a `MachineSRM` and a `MachineUD`
(from the tests which build them).

## Unused code

Functions and methods whose name is used nowhere else (package, tests, tutorials): 125, all
never run by the tests. 88 are pyfemm wrappers of `femm_handler.py` (kept: whole FEMM API).
The 37 others, to delete or to test:

- `scidatatool`: `VectorField.change_periodicity` (151 lines), `DataND.compare_magnitude_along`,
  `DataND.compare_phase_along` (70 each), `has_period` of `Data1D`, `DataLinspace`, `DataND`,
  `DataPattern`, `Data._set_normalizations`, `DataND._set_values`;
- `electrical`: `EEC_SCIM._comp_flux_mean` (90 lines);
- `output`: `LUT.set_default_simulation`, `OutMag.get_demag`, `OutLoss.get_loss_density_ag`,
  `XOutput.get_symbol_list`;
- `simulation`: `OPdq.set_U0_UPhi0`, `OPslip.set_U0_UPhi0`;
- `machine`, `slot`: `Winding.plot_radial`, `Bore.comp_Rmax`, `HoleM52R.get_height_magnet_id`,
  `HoleMag.comp_mass_magnet_id`, `Slot.comp_height_opening`;
- `mesh`: `MeshSolution.pop_solution`; `import_data`: `ImportGenVectLin.comp_step`;
- `interfaces`: `ElmerResults.load_columns`, `RuleComplex._set_fct_name`;
- `_core`: `ClassInfo.get_prop_types`, `is_complex_annotation`;
- `gui`: `update_text` (`d_mat_lib.py`), `MPLCanvas.refresh_fig`, `SidebarWindow.close_application`,
  `ObjectItem.clearChildren`, `CheckableComboBox.timerEvent`, `qCleanupResources` (generated).

Used by the tests only (34, public methods mostly): `DriveWave.get_wave`,
`EEC_PMSM.comp_torque_sync_rel`, `Machine.plot_anim_rotor`, `DataND.plot_3D_Data_Animated`,
`MeshMat.find_element`, `get_real_point` of the reference elements, `XOutput.get_pareto_index`,
`plot_fitting` of the loss models, `Slot.convert_to_SlotUD2`, `Hole.convert_to_UD`...
