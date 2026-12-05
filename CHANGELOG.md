# Changelog

All notable changes to pyleecan are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2.0.0] - Unreleased

Differences between pyleecan v1 (1.5.2, branch `legacy`) and v2. How v2 was made is in
[docs/v2](docs/v2/roadmap.md).

| | v1 | v2 |
|---|---|---|
| Definition of a class | a CSV file, a generated module, one file per method | one module |
| Class library | generated setters, checks, copy and save code | pydantic |
| Python files of the package | 2648 | 640 |
| Parameters with a type hint (without the GUI) | 1 % | 75 % |
| Access to the containers | parent links (`slot.parent`) | arguments (`lam=lam`) |
| Import | `from pyleecan.Classes.SlotW11 import SlotW11` | `from pyleecan.slot import SlotW11` |
| SciDataTool, SWAT-EM, SMOOT | external libraries | in the package |
| File formats | `.json`, `.json.gz`, `.h5`, `.pkl` | `.json` |
| CI | none in the repository | lint and tests on each push |

### Upgrading from v1

- `pip install "pyleecan<2"` to stay on v1. `pip install pyleecan[all]` installs v2 with everything v1 had
  (GUI, FEMM, PyVista...); `pip install pyleecan` alone has no GUI (see the extras below).
- Machines, materials and results saved by v1 in `.json` and `.json.gz` files load in v2.
  Save the `.pkl` files as `.json` or `.h5` with v1 first; `.h5` files are converted by
  `pyleecan-migrate files`.
- User code and user classes (CSV files): `pyleecan-migrate`, with a guide for people and AI
  agents (`tools/migration`). 97 % of the v1 tests passed once converted by the tool,
  without editing. The code using your classes imports them from their new package
  (`--classes`). Code written for the drafts of v2: `needed(value, "name")` is `value`,
  `lam.needed_slot()` is `lam.slot`.
- Tutorial of the migration: `.h5` files, user classes and the scripts using them
  (`tutorials/tuto_migration_v1.ipynb`).
- An import of v1 raises an error giving the import of v2.

### Added

- **VS Code workspace**: `pyleecan workspace` writes `<folder name>.code-workspace`, the folder (a project or the
  clone) and the folder of the user of pyleecan, whose path depends on the system (VS Code expands no variable
  in the folders of a workspace: written on each computer, not committed).
- **Documentation site** (Sphinx, `docs/`): a user guide (concepts, a first simulation), how-to guides
  (change a machine, sweep operating points, FEMM settings), a developer guide (setup, package, writing a
  class, tests), the API generated from the docstrings (one page per module and class), the migration guide,
  the changelog; the code of the pages is run by the tests; built at each push, published on GitHub Pages at each
  release.
- **Loss models** (#751): frequency-domain models (Bertotti, Steinmetz, Joule, proximity,
  magnets, windage), fitted or given coefficients, fitting plots, `LossFEA`, losses of
  multi-simulations, input and output power, efficiency and torque in `OutLoss`.
- **Losses of the magnetic model**: `Magnetics.loss_dict`, the loss models of the losses computed from the
  magnetic fields by name (`LossName` of `pyleecan.output.out_loss`: "stator core", "rotor core", "rotor magnets",
  "stator proximity"), run after the models of the simulation (`Magnetics.comp_losses`, in `OutLoss.loss_dict`;
  the mesh solution computed for them, kept with `is_get_meshsolution`); without loss model (`simu.loss`), the
  overall losses and the power balance (`OutLoss.comp_power`: input and output power, efficiency, mechanical
  torque). `MagLUT` and `MagLUTdq`: `type_loss_interp`, "mesh" the loss models on the interpolated mesh solution
  of the table (default), "coeff" the coefficients of the losses of the table interpolated.
  `get_loss_models` of each physical model, the loss models of the losses it computes, as the ones of `LossFEA`:
  `Magnetics.get_loss_models(machine=machine)` (cores, proximity, magnets; `type_loss_model_core`,
  `is_stacking_factor`), for `loss_dict`; `Electrical.get_loss_models(machine=machine)` (Joule losses of the stator)
  and `Mechanics.get_loss_models()` (windage), for their `loss_dict` to come; the functions
  `get_loss_models_elec`, `_mag` and `_mech` of `pyleecan.loss.utils.models`, also used by `LossFEA`. The axes of the losses in the
  magnetic axes (`Magnetics.comp_axes`: "time_loss", the longer period of the stator and rotor frames without
  anti-periodicity, "freqs_loss", the mean values), the same as `LossFEA` (`pyleecan.loss.utils.axes`), stored in
  `OutLoss.axes_dict` with the losses (`OutLoss.get_meshsolution`).
  The loss models take the temperatures (`Tsta=`, `Trot=`) in place of the `Loss` object
  (`model.comp_loss_freq(Tsta=20, Trot=20, output=output)`).
- **GUI pages with errors per field**: a page edits a draft, given to the machine when it is valid.
  The message of the class is shown on the field and above the outputs, the missing fields
  after a first Next; an unfinished machine can be saved. Simulation and materials: a refused
  or missing value is shown, and stops the run or the save.
- **Look-up tables on a grid of dq currents**: a `LUTdq` is computed on a rectangular grid of (Id, Iq) and reduced
  to it (`comp_grid`, `get_grid()`: the table without the outputs of its simulations): flux linkages, secant and
  incremental inductances, torque and its ripple, interpolated linearly on the grid by `interp("Lds", Id, Iq)`
  (scipy `RegularGridInterpolator`, NaN outside). `LUTdq.comp_MTPA` and `LUTdq.comp_power`: the operating point
  of maximum torque per ampere, or of a power asked, at a speed within the voltage and current limits, searched on
  the grid of the table. `ElecLUTdq(LUT_enforced=LUT)`: the outputs of `Electrical`, the parameters of the
  equivalent circuit interpolated in the table at the operating point (`EEC_PMSM.update_from_ref`: flux linkages,
  secant and incremental inductances, new fields `Ld_inc`, `Lq_inc`), the resistance given or computed (not in the
  table); `ElecLUTslip(LUT_enforced=LUT)` for the tables of the induction machines. `Electrical` has no table: its
  parameters are given or computed (`set_eec_parameters`, the step a model of a table replaces). `MagLUT` and `MagLUTdq` (`pyleecan.magnetics`): the air gap flux density, the winding flux linkage and the mesh solutions of the table (for the losses), at the operating point (`MagLUT`) or interpolated linearly on the grid at the dq currents of each time step, PWM included (`MagLUTdq`), at any speed (same electrical angles); the torque from the interpolated flux density (Maxwell stress tensor). `OP.is_same_OP`, `LUT.is_same_OP`, `LUT.get_index_OP`, `LUTdq.get_interp_weights`; `angle_elec_deg` normalization of the time axis.
- **MTPA by optimization**: `LUTdq.comp_MTPA` maximizes the torque within the current and voltage limits, then
  below full load finds the best point giving the torque asked (`scipy.optimize.minimize`, SLSQP, started from the
  best point of a grid of `n_interp` currents): the torque asked reached, the limits met. Options: `interp_method`,
  the interpolation of the flux linkages, "linear" (default, as `LUTdq.interp`) or "spline" (smooth, faster: 8 against
  27 ms a point on the Prius table); `objective`, "torque" (default: the lowest current, MTPA) or "efficiency" (the
  lowest losses: Joule and the losses of the simulations of the table); the same options in `UseCaseMTPA`.
- **Use cases** (`pyleecan.use_case`): a study defined once and called, `use_case(fidelity="fast")`. A kind of
  study is a class which builds its simulation from a few choices (`UseCaseLUTdq`: the currents of the grid, by
  their values or their bounds and number, the speed, the steps, the magnetic models; `UseCaseMTPA`: the
  Maximum Torque Per Ampere of a PMSM from its table (`lut_case`: a `UseCaseLUTdq` run first, `lut_path`: the file
  of a table, or `lut_dq`: the table), by load rate and speed within `Urms_max` and `Irms_max`, the electrical
  model of the table at these points, and its magnetic model with the magnetic losses (`is_loss`, the table computed
  with its mesh solutions);
  `UseCaseSimu`: the objects given, for any other study); a use case is an object of it. `UseCase`, the engine shared by all of them: the
  machines (objects or names of library machines), the variants compared (several machines, magnetic models, or
  `axes` of changes of the simulation: a `VarParamSweep` around the multi-simulation of the study), the changes
  of the fidelity "fast" (`fast={"n_Id": 2, "simu_changes": {"mag": {"Kmesh_fineness": 0.5}}}`: keyword arguments
  by field, for the non-regression tests), a use case given in a field run first (a look-up table for a study
  which needs one), the output saved (`save_path`, reused with `is_reuse_output`), the values asked and their
  expected values (`Reference`: tolerance, source). The `UseCaseResult` gives the output, the variants, the
  values, `check()` against the references and `compare(other)` with another result.
- `load_machine("Toyota_Prius")`, `load_material("Copper1")`: library of pyleecan, without its path.
  The library is sorted in subfolders: machines by type (`machine/ipmsm`, `machine/scim`...), materials
  by kind (`material/lamination`, `material/magnet`...); `library_path("machine", "Toyota_Prius")` gives
  the path of a file.
  The class expected, if given, types the object for the editors and ty and is checked at the load:
  `load_machine("Toyota_Prius", MachineIPMSM)`, `load(path, MachineSCIM)` (a `LoadWrongTypeError` for
  another class); without it, `load_machine` gives a `Machine`, `load_material` a `Material`, `load` a
  `PyleecanModel`. `load`, `load_machine`, `load_material`, `library_path` and `USER_DIR` are typed when
  imported from `pyleecan`.
- `Class.from_object(other)`: object of another class with the shared fields.
- `MagFEMM(is_show_window=True)`: FEMM started with its window, to follow the drawing and the solving
  (each worker in its own window); without window by default.
- `PYLEECAN_USER_DIR`: folder of the user files.
- `gmsh_pyleecan.gen_3D_mesh(..., options={"Mesh.MeshSizeMax": 0.005})`: gmsh options set after the ones of
  the files of the user (`~/.gmsh-options`), which can change the mesh sizes.
- Figures in marimo notebooks: the plots of pyleecan (`machine.plot()`), and every matplotlib figure or axes
  ending a cell once pyleecan is imported, are shown in the interactive viewer of marimo (pan, zoom,
  coordinates) in place of a static image; out of a notebook, in their window as before (`show_fig`).
- API policy (`docs/developer/api_policy.md`): semantic versioning on the public API (the `__all__` of the
  packages, the errors, the fields and public methods of their classes, the files); a name to remove is deprecated
  in a minor version (it works and raises a `DeprecationWarning`), removed in the next major version at the
  earliest. The public API is recorded (`tests/data/public_api.txt`) and tested, so that a change is made on
  purpose. v1 had no such policy.
- Release by a tag (`.github/workflows/release.yml`, `docs/developer/release.md`): version and CHANGELOG checked,
  tests, the wheel installed alone and checked without the extras, published on PyPI by Trusted Publishing, GitHub
  release with the section of the CHANGELOG (archived by Zenodo). The page of PyPI links to the documentation and
  the CHANGELOG, and says the package is typed (`py.typed`, `Typing :: Typed`).
- Installation extras `gui` (PySide6, openpyxl, xlrd), `femm` (pyfemm), `mesh` (PyVista, meshio, pyuff),
  `excel` (openpyxl, xlrd), `gif` (imageio), `motorcad` (sympy), `gmsh`, `optimization`, `omp`, `all`. These
  libraries were required in v1: `pip install pyleecan` is now enough to compute and plot with matplotlib in
  scripts, without the GUI and VTK (hundreds of MB). Every module imports without them except the GUI, FEMM and
  PyVista ones, whose error names the extra (tested).
- Dependency groups `notebook` (marimo, the notebooks of the tutorials) and `jupyter` (the old `.ipynb`
  tutorials, until they are converted to marimo).

### Changed

- **Mechanical model** (package `pyleecan.mechanics`, was `pyleecan.structural`): `Simu1.mech` (was `Simu1.struct`) is a
  `Mechanics` holding its sub-models: `stress`, the stress model (`Stress`, was `Structural`; `StressElmer`, was
  `StructElmer`), later the modal analysis, vibrations and noise, and the mechanical losses. `Output.mech` (was
  `Output.struct`) is an `OutMech` (was `OutStruct`). Files of v1 load (`simu.struct = StructElmer(...)` becomes
  `simu.mech = Mechanics(stress=StressElmer(...))`); the migration tool renames the classes and the field of the
  known simulations and reports the other uses of `struct`. The `struct` of a material (`MatStructural`) is unchanged.
- **Solutions of the mesh of the magnetic models**: `solution_list` of `MagFEMM` and `MagElmer`, the
  labels of the solutions kept in the mesh solution (`is_get_meshsolution`), replaces `type_meshsolution`; default
  `["B", "A_z^{element}"]`
  (what the loss models need, the old `type_meshsolution=1`; the old default kept B, H, mu and A of the elements and
  nodes: give `solution_list=["B", "H", "\\mu", "A_z^{element}", "A_z"]`, ForceTensor needs B, H and
  `\mu`). MagFEMM gives `MagFEMM.SOLUTIONS`: B, H, the relative permeability `\mu` (now a vector, x and y, unit
  relative: it was mu_x with the unit H/m), the magnetic energy density `w_{mag}` (new; FEMM 5.0), A of the
  elements and of the nodes (`A_z`). `MagElmer` gives `MagElmer.SOLUTIONS`: "B", "A", "H", "J" (its default: all
  four, as before). The labels are checked when the field is set (a list of `Literal`: `FEMMSolutionLabel` of
  `pyleecan.magnetics.mag_femm`, `ElmerSolutionLabel` of `pyleecan.magnetics.mag_elmer`). `MagLUT` interpolates
  all the solutions of the mesh of its table (the `solution_list` of the model which computed the table).
- **Torque of the magnetic models**: `Magnetics.type_torque` (every model) replaces `MagFEMM.is_calc_torque_energy`:
  `"MST"` (default) the Maxwell stress tensor in the air gap, from the air gap flux density; `"model"` the torque of
  the solver (FEMM: weighted stress tensor on the rotor, the default of v1, its docstring said "energy" by mistake;
  Elmer: torque of the rotor group, given before whatever the setting). Give `type_torque="model"` to keep the
  torques of v1. The look-up tables and `MagLUT` / `MagLUTdq` use the Maxwell stress tensor only.
- **Layout**: class packages at the root (`pyleecan.slot`, `pyleecan.machine`...), functions of a
  package in `<package>/utils`, `interfaces` (FEMM, GMSH, PyVista, Elmer, Motor-CAD), `gui`, `library`. Old
  and new paths: `tools/migration/name_map.csv`.
- A method which can't do without an optional object or value says so (`LamSlot needs a slot`, `You
  must set Lmag`: `ValueError`) in place of an `AttributeError` on None.
- `LamSlotMag.build_geometry`: `is_magnet` is the last argument, as in the other laminations.
- Magnetic solve (`MagFEMM`, `MagElmer`): a slice is solved by `solve_slice` (was `comp_flux_airgap`). `MagFEMM`:
  `solve_timesteps` (was `solve_FEMM` and `solve_FEMM_parallel`: one worker is the usual case of several),
  `solve_worker`, `solve_timestep`; `comp_flux_airgap` reads the air gap flux density from the solution of FEMM.
- Methods of `femm_pyleecan` without `_FEMM` (a name of the time they were functions): `comp_torque`,
  `comp_Phi_wind`, `draw_machine` (was `draw_FEMM`), `draw_lamination`, `update_simulation`... (the migration tool
  converts the v1 functions to them); `MagFEMM.get_mesh_results`. `draw_FEMM` of the geometry is kept.
- `Ndisc` is accepted by `comp_height` and `comp_surface` of every slot (not used by the analytical
  ones); `Slot.build_geometry_active(Nrad, Ntan, is_simplified, ...)` on every slot.
- **Containers given as arguments**: `slot.comp_height()` -> `slot.comp_height(lam=lam)`
  (about 730 methods). Without it, a `TypeError` names the argument.
- **Constructors**: keyword arguments only; unknown arguments and attributes are refused.
- **Dimensions to give**: `SlotW11`, `SlotW11_2`, `SlotW23`, `HoleM60` to `HoleM63` had None as default
  dimensions (`SlotW11()` gave a slot that fails later); they must be given, except `W1`, `W2` or
  `W3` (constant tooth) and the magnets of `HoleM61`. Files with missing values load.
- **None** only in the fields typed `X | None`; `-1` is no default value any more (leave the
  argument out).
- **Fields to give** (the ones a complete object always has, typed without `| None`): `axes` and `values`
  of `DataTime`, `DataFreq` and `DataND`, `values` of `Data1D` and `DataPattern`, the axes and values of both
  domains of `DataDual`, `initial` of `DataLinspace`, `vector` of `NormVector`, `function` of `NormFunc`. The
  constructor names the missing ones (`CheckTypeError`); files with missing values load.
  `DataND.export_along` needs `save_path`.
- **Never None** (default kept, None refused): `slot` of `LamSlot`, `winding` of `LamSlotWind` and
  `LamSlotMultiWind`, `conductor` of `Winding`, `magnet` of `LamSlotMag` (`magnet_north`, `magnet_south` of
  `LamSlotMagNS`), `point_ref` of `Surface`, `mag` of `Material`, `alpha` of `LamSlotMulti` (empty array),
  `Lew_enforced` of `EndWinding` (0). A lamination without slot is a `Lamination`, without winding or magnet a
  `LamSlot`; a null in a file loads as the default (`Material.mag`, `Lew_enforced`). `delta_q` of
  `BoreSinePole` is required. A missing property says which one (`Material.comp_mass`: `struct.rho`,
  `elec.alpha`, `alpha_Br`, `delta`, `coil_pitch`, `Lfra`). `Magnet.comp_length(lam=)` (`Lmag` None: length of
  the lamination), `Winding.comp_length_endwinding(lam=)`, `Skew.comp_angle` returns `(angle_list, z_list)`,
  `LamH.get_pole_pair_number` raises without hole.
- **Meshes**: `field` of `SolutionData`, `SolutionVector`, `SolutionMat` and `ImportData` is required; the
  coordinates and indices of `NodeMat`, the connectivity and indices of `ElementMat` are empty arrays by default,
  `MeshSolution.group` an empty dict, `Solution.label` and `OutLossModel.group` an empty text (never None: a null
  in a file loads as the default). `ElementMat.get_connectivity` always returns an array.
- **Outputs**: a value not computed yet says what to run (operating point, axes, mesh solution, winding flux...).
  `XOutput.get_output(index)`: the output of a simulation of the list, an error if it failed
  (`stop_if_error=False`). `OutLossModel.get_loss_scalar` uses `OP.get_felec()` (the frequency from the speed
  when `felec` is not given).
- **Simulation models**: a missing value says which one and what to do: the operating point of the input
  (`Input.OP`), the operating points of a `VarLoad` (`OP_matrix`), the parameters of an equivalent circuit
  (`comp_parameters`), the look-up table of `ElecLUTdq`, the slices of `SliceModel`, the density of a
  lamination (loss models). `FieldMissingError` is a `ValueError`. `OutMag.get_meshsolution()` raises without
  mesh solution (`is_get_meshsolution=True`) instead of returning None. `Simulation.layer` is 0 by default,
  `ForceTensor.tensor` and `Loss.model_dict` an empty dict (a null in a file loads as the default).
  `comp_coeff` of `LossModelSteinmetz`, `LossModelBertotti` and `LossModelProximity` returns the coefficients
  (the ones given, the others fitted), and reads the loss data only to fit. `OPMatrix.get_OP_array` raises
  `OPMatrixException` for a column which is not set. `LossModelMagnet.comp_kseg`: `Lmag` None is the length of
  the lamination.
- **Currents of a PWM voltage** (`EEC_PMSM.solve_PWM`): the circuit solved in the dqh frame for each voltage
  harmonic, the fundamental included (0 Hz, with the back-emf of the magnets), with the incremental inductances
  for the harmonics (`Ld_inc`, `Lq_inc`, from the grid of a `LUTdq`; the secant ones without) and the secant ones for
  the coupling terms; it returns the currents and the fundamental (`Id`, `Iq`, `Ud`, `Uq`) instead of a
  spectrum merged afterwards (`is_dqh_freq` removed). Fixed: with the default direction of the currents
  (`current_dir=-1`), each harmonic got the impedance of the one `2 * felec` away. `Electrical.gen_drive` returns
  the voltage on the time axis of the simulation (the time axis is no longer replaced by the one of the PWM);
  continuous PWM (SPWM, SVPWM) on their theoretical frequencies, without the spectral leakage of the FFT
  (`OutElec.comp_PWM_theoretical_frequencies`). `InputCurrent` gives a copy of its operating point to the
  output: the electrical model no longer changes the input.
- **Interfaces, use cases, GUI**: the Motor-CAD converter without machine raises `ConvertionError` ("The
  converter has no machine"); the FEMM handlers raise `FEMMError` when FEMM is not open. Required in the
  constructor: `P_obj_path` and `other_key_list` of `RuleSimple`, `param` and `equation` of `RuleEquation`,
  `ImportGenPWM.Vdc1` is 2 by default (a null in
  a file loads as the default). A `PostPlot` without `method` logs what to give. The structural model checks
  the operating point and the elastic values of the material (`Ex`, `nu_xy`, `rho`).
- **API**: `model_dump` / `model_validate` for `as_dict` / `from_dict` and `init_dict=`,
  `model_copy(deep=True)` for `copy()`, `==` for `compare()`, `load` for `init_str=`.
- **Functions moved to their classes** (`get_area` -> `MeshSolution.get_area`, the dqh
  transformations of the `Data` classes, the winding matrix transformations...), FEMM, GMSH and
  PyVista functions in one interface object each.
- `OutMag.meshsolution` has the stator and rotor fields (`B_S`, `B_R`), merged by
  `OutMag.get_meshsolution()`.
- Setting `W3` of a slot with constant tooth clears `W1` and `W2`, computed again when needed.
- Normalization classes `NormRef`... (v1: `Norm_ref`); the names of v1 are accepted in files.
- Results in the folder of the user by default, no longer in the package.
- Folder of the user: the log file is `pyleecan.log` (v1: `Pyleecan.log`), limited to 10 MiB (then renamed
  `pyleecan.log.1`, the previous one deleted); the style sheet of the GUI in `gui/`, the colors of the plots in
  `plot/` (the folders `GUI/` and `Plot/` of v1 still read).
- GUI: a value out of the limits is refused with a message (it was replaced by the limit); a
  wrong page can't be left forward, from the list of steps either; a value which is not edited
  is not rounded to the digits shown.
- `DATA_DIR` is the folder `library` of the package; `ROOT_DIR`, `TEST_DIR` and `GUI_DIR` of
  `pyleecan.definitions` are removed (wrong in an installed package, or not used).
- Configuration: one package (`_core/config`); default font `sans-serif` (the one of matplotlib).
- The colors of the plots are read when a plot is made: a change of the configuration is seen without
  restarting. The files of the library do not hold paths of the computers of their authors any more.
- Python 3.11 or more, numpy 2, pydantic 2.13 or more; minimum versions raised to the first ones working
  with numpy 2 and Python 3.11: pandas 2.2.2, scipy 1.13, meshio 5.3.5, xlrd 2.0.1, deap 1.4.1 (`optimization`).
- Fields without None when it was only a default: `InputVoltage.rot_dir`, `phase_dir`, `current_dir` are the
  reference directions (`ROT_DIR_REF`... of `simulation/input.py`) by default, `angle_rotor_initial` 0 (computed
  from the machine), `EEC.Tsta` and `Trot` 20, `OPMatrix.is_output_power` True, `MagFEMM.file_name` "",
  `OutMag.Tem_norm` 0.001; a None of a v1 file loads as the default. `OutMech.meshsolution` is None until the
  mechanical model computes it (it was an empty `MeshSolution`), as the other outputs.
- Containers empty in place of None: `OutMag.Phi_wind` and `Phi_wind_slice`, `LossModel.coeff_dict` and
  `OutLossModel.coeff_dict`, `OutMagFEMM.FEMM_dict`, `OutMagElmer.FEA_dict`, `OutMech.FEA_dict` are `{}` by default
  (also after `clean`), `OPMatrix.col_names` `[]`; test them with `if not x:`. A None of a v1 file loads as empty.
  `OutLossModel.get_loss_scalar` without coefficients returns `scalar_value` (an empty `coeff_dict` gave 0).
- Version 2.0.0a1 (pre-release). The version of a file is compared as in PEP 440 (`packaging`, a new dependency):
  a file saved by a pre-release (`pyleecan_2.0.0a1`) loads; the comparison of v1 failed on it.
  `pyleecan.__version__` is read from the installed package: the version is only written in `pyproject.toml`.
- The `comp_*` methods of the equivalent circuits return what they set: `EEC.comp_R1`, `EEC_PMSM.comp_Ld`,
  `comp_Lq` (None without current on the axis), `comp_Phidq` (`(Phid, Phiq)`), `comp_Phidq_mag`
  (`(Phid_mag, Phiq_mag)`), `EEC_SCIM.comp_K21` (`(K21Z, K21I)`), `comp_R2`, `comp_L1`, `comp_L2`.

### Removed

- Class generator, CSV files, parent links, imports of v1.
- `.h5`, `.pkl` and `.json.gz` files are not written any more.
- Constants never read: `IS_SYMMETRICAL` of the slots, `NAME` of the windings, `MESH_PROP_LAB`.
- `EEC_LSRPM`: never finished, it did not run in v1 either (fields which do not exist).
- FEMM 4.2 on Linux through wine (commands exchanged by files): FEMM 5.0 runs on Linux
  (`tools/femm/build_femm5_linux.sh`). FEMM 4.2 stays on Windows (COM).
- A file path given for an object (`LamSlotWind(slot="slot.json")`): `load(path)`; a method
  replaced on an object.
- Unused code: `comp_MTPA` (it did not run), `comp_loss_joule`, `create_surface`,
  `comp_FEMM_Jcus`, `create_FEMM_bar`, `get_arrows_plt`, `plot_2D_Data`, `plot_3D_Data`,
  `getattr_recursive`, `short_filepath`, widgets `WImport`, `WImportLinspace` and
  `WImportMatrixTable` of the GUI...
- `get_machine_from_parent` (`OP`, `EEC`), container methods of `Notch`.
- Look-up tables: `ElecLUTdq` computes no table (`comp_LUTdq`, `LUT_simu`, `is_grid_dq`, `n_Id`, `n_Iq`, `Id_min`,
  `Id_max`, `Iq_min`, `Iq_max` removed): the table is computed by `UseCaseLUTdq` and given in `LUT_enforced`
  (required); it solves the equivalent circuit at the operating point of the input, the MTPA and the power search
  are methods of the table (`solve_MTPA`, `solve_power`, `n_interp`, `Urms_max`, `Jrms_max`, `Irms_max`,
  `load_rate` of `ElecLUTdq` removed: arguments of `LUTdq.comp_MTPA` and `comp_power`); `Electrical.LUT_enforced`
  removed (`ElecLUTdq`, `ElecLUTslip`); `InputCurrent` without currents is an error. `LUTdq` interpolates on its grid only: `get_L_dqh`, `get_Lm_dqh`, `interp_Phi_dqh`,
  `interp_Ploss_dqh`, `interp_Tem_rip_dqh` and the tables on a cross of currents (Id at Iq = 0, Iq at Id = 0)
  removed.

### Code quality

- **One module per class**, written by hand, with its fields and methods: 265 CSV files, the
  generator and the generated code are deleted; the methods (1924 files in v1) are in their
  class. One definition of a field: type, limits, unit and description.
- **Docstrings after PEP 257**: summaries start with a capital letter and end with a period (ruff D400, D403,
  D415, a test for the modules and classes); field descriptions are short phrases, capital letter, no final period,
  the unit last.
- **Fields described in the `Attributes` section** of the class docstring only, shown by the editors when hovering
  the field (Pylance) and read at run time (GUI help texts, also in an executable); `tools/docs/write_attributes.py`
  writes the type, default and limits of each field there.
- **Units in the descriptions**: the unit of a field ends its description, `Slot isthmus width [m]` (`[m or rad]`
  when a boolean field chooses it, `SlotW11.H1_is_rad`); read at run time from the description
  (`description_unit`), no longer in `json_schema_extra`. The user classes converted by `pyleecan-migrate` follow
  it.
- **Pydantic**: the validation, copy, dump and errors are those of a library; a user class is
  a normal Python class, without generation.
- **No parent link**: the inputs of a method are its arguments, seen and checked by the tools.
- **Type hints**: 75 % of the parameters without the GUI (1 % in v1); checked with `ty`
  by the CI, without any error in the whole package (but the vendored code and the modules
  compiled from the `.ui` files). ty is still a preview (0.0.x), and its check of the variables which may be
  unbound is off in 15 packages not cleaned yet (`[[tool.ty.overrides]]` of `pyproject.toml`).
- **Names**: packages and modules in snake_case, absolute imports, checked by `ruff` and
  tests; editors can navigate, complete and rename.
- **Lint rules** (`ruff check`, `[tool.ruff.lint]` of `pyproject.toml`, checked by the CI without any warning; the
  vendored code and the modules compiled from the `.ui` files apart; v1 had syntax errors and undefined names only):
  - `E9`: syntax errors.
  - `F` (pyflakes): undefined names, unused imports (464 removed) and local variables (225 removed; `tests/validation`
    apart, its expected values never compared are to compare first), redefinitions, f-strings without placeholder,
    arguments of `.format`, repeated keys of a dict, `import *`.
  - `E722`: no bare `except:` (it caught `KeyboardInterrupt`: Ctrl+C swallowed during a long run).
  - `B006`: no mutable default argument (`[]`, `{}`: shared by every call; `None` and the value made in the body).
  - `B011`, `B015`, `B017`, `B018`, `B020`: no `assert False`, no comparison or expression without effect (7 checks
    of the GUI tests had lost their `assert`), the exception expected by `pytest.raises` named, no loop variable
    overriding its iterable.
  - `B007`: no loop variable left unused (one was a bug: the centers of `VentilationPolar`, see the bug fixes).
  - `B905`: `zip(..., strict=True)`: sequences of different lengths raise an error instead of being cut silently to
    the shortest (46 calls; the pairs of neighbours with `itertools.pairwise`).
  - `PLW2901`: a loop variable is not assigned in its loop (the new value is named apart; a Motor-CAD
    converter incremented its `for` index, without effect).
  - `RUF012`: a mutable class attribute is a `ClassVar` (the settings of the GUI pages), or a field
    (`Field(default=[...])`, copied for each object); a GUI test shared its materials between tests.
  - `T201`: the package writes through its logger, not `print` (40 calls: the optimizers, Elmer, the loaders, the
    data warnings), so that an application gets them and they reach the log file; kept where printing is asked
    (`is_print`, the `pyleecan workspace` command, the progress bar of the console).
  - `BLE001`: no `except Exception` hiding an error, out of the GUI (which shows the error of any computation
    instead of stopping): the exception expected is named (`KeyError`, `UnitError`...), or the catch-all stays with
    its reason and the error goes to the debug log (summaries, plots, the functions given by the user). A Motor-CAD
    test caught its own assertion: its check could never fail.
  - `UP` (pyupgrade): the syntax of Python 3.11 (`list[int]`, `X | None`, f-strings, `format`), without the
    leftovers of Python 2 (`class A(object)`, `# -*- coding: utf-8 -*-`, `super(A, self)`); about 600 changes.
  - `I` (isort): imports sorted in groups (standard library, third party, pyleecan), fixed automatically.
  - `B904`: an error raised while handling another one keeps it as its cause (`raise ... from error`: the traceback
    shows the original error, not "During handling of the above exception, another exception occurred").
  - `E711`, `E712`, `E721`: comparisons to `None`, `True` and `False`, and of types, with `is` / `not`.
  - `TRY002`: no `raise Exception(...)` (127 in v1): the class of the error, so that a caller can catch it
    (`ValueError` for a wrong value, `FieldMissingError` for a value not given or not computed yet, `TypeError`,
    `NotImplementedError`, `FileNotFoundError`, `RuntimeError` for a failure of a geometry algorithm,
    `FEMMError`); all are subclasses of `Exception`, a code catching `Exception` still catches them.
  - `PLW1514` (a preview rule of ruff, checked by `tests/conventions/test_open_encoding.py`): the encoding of each
    file opened in text mode, UTF-8 for the files of pyleecan (arrays, winding CSV, data exports), the code page of
    the system (`"locale"`) for the ones of FEMM, Elmer and Motor-CAD; the default was the code page of the system,
    so a winding file with a non-ASCII character written on Windows was not read the same on Linux.
  - `TID252`: absolute imports. `N999`: modules in lowercase.
  - `D400`, `D403`, `D415`: docstring summaries starting with a capital letter and ending with a period (PEP 257).
  - `D208`, `D209`, `D214`, `D406`, `D407`, `D409` to `D412`, `D414`: the numpy sections of the docstrings as
    napoleon reads them (Sphinx): the dashed underline of the length of the name, blank lines around, no empty
    section (about 400 fixes).
  - `D104`: a docstring for each package (110 written: the GUI pages say the class they edit).
  - `E402`: imports at the top of the module (the GUI package checks PySide6 first: kept with its reason).
  - `W`: no invalid escape sequence (`"\("`: an error in a future Python), no trailing white space.
  - `RUF100`: no `noqa` comment without effect.
  - `N802`, `N803`, `N806`: names of functions, arguments and variables in lowercase (PEP 8), in the modules new in
    v2 (`use_case` and its tests); the modules of v1 keep their names in 2.0, not to differ too much from v1.
- **Normal imports**: the generated classes of v1 imported each method in a `try`, and classes by
  their name when a method ran; names only known when the program runs (class of a
  file) are the only ones found by name.
- **Errors** in one module (255 classes, one each; v1 had a copy in each class), public names in
  `pyleecan.errors`.
- **Duplicates removed**: functions of SciDataTool copied in pyleecan, intersection and circle
  helpers, dqh transformations; one loader and one saver; the 64 GUI modules which
  copied the limits and texts of the classes.
- **Git history** kept through the move (blame and log of the v1 lines).

### Performance

v2 starts, loads, saves and responds faster; the computation of a simulation is unchanged. The gains of the
table below are in the work of pyleecan itself (imports, objects, files, plots, GUI); a simulation without FEMM
takes the same time as in v1. In a study most of the time is spent in FEMM: its gains come from reading the air
gap flux density at once and from FEMM 5.0 (below), not from the rewrite of the classes. To be measured again on
use cases before the release (memory and speed, `docs/v2/backlog.md`).

Measured on 2026-12-01 (Windows 11, Python 3.14, `tools/benchmark/benchmark.py`); ratio v2 / v1: below 1,
v2 is faster.

| | v1 | v2 | ratio |
|---|---:|---:|---:|
| save and load of an output | 87 ms | 9.4 ms | 0.1 |
| `LamSlotWind()` | 168 us | 22 us | 0.1 |
| plot of a machine | 185 ms | 34 ms | 0.2 |
| import of the simulation classes (new process) | 2.9 s | 0.65 s | 0.2 |
| import and load of a machine (new process) | 2.2 s | 0.47 s | 0.2 |
| deep copy of a machine | 0.34 ms | 0.10 ms | 0.3 |
| save a machine | 2.1 ms | 0.74 ms | 0.35 |
| `Segment()` | 1.25 us | 0.54 us | 0.4 |
| start of the GUI (window of a machine) | 4.3 s | 2.1 s | 0.5 |
| every page of the GUI | 480 ms | 235 ms | 0.5 |
| import of one slot class (new process) | 0.55 s | 0.32 s | 0.6 |
| `build_geometry` (Toyota Prius) | 6.3 ms | 4.5 ms | 0.7 |
| simulations without FEMM | | | 0.9 to 1.0 |
| load 37 machine files | 38 ms | 38 ms | 1.0 |
| `==` of two machines | 32 us | 33 us | 1.05 |

- The values are checked, yet the objects are built faster: the usual values (numbers, texts, booleans with
  their limits) are checked by pyleecan (`_core/fast_fields.py`), the others go through pydantic. It is a second
  implementation of these checks, tested to give the same values and errors as pydantic for each field of each
  class (`tests/src_pyleecan/core/test_fast_fields.py`); the copy and `==` are pyleecan's too
  (`PyleecanModel.__deepcopy__`, `__eq__`). No parent link to set on each assignment, no reference cycle: an object is freed when it is no
  longer used.
- Imports: the libraries (`matplotlib`, `scipy`, `vtk`, `pandas`...) are loaded when they are used.
- Imports: the field descriptions are read from the class docstrings, not from the source of the modules (which
  an executable may not have): every class 1.27 s -> 0.49 s, the simulation classes 0.58 s -> 0.25 s (Linux,
  Python 3.13, 2026-12-04, before the table above was measured again).
- FEMM: the air gap flux density is read by one call for each time step (simulation with losses: 31 s -> 21 s).
- Memory of a simulation, imports included: 451 MB (1045 MB in v1), measured on 2026-12-01 on a simulation not
  recorded; to be measured again, with the case, before the release.
- FEMM 5.0 (Windows, without window): 3 to 4.6 times faster than FEMM 4.2, which still works. Version: environment
  variable `PYLEECAN_FEMM` or `config_dict["MAIN"]["FEMM_VERSION"]` (`"4.2"`, `"5.0"`), else the installed one (5.0 when both are).
  Linux: `tools/femm/build_femm5_linux.sh` builds FEMM 5.0 from its sources into `~/.local/opt/femm-qt`, where pyleecan
  finds it (no package of FEMM 5.0 for Linux yet).
- FEMM, skewed machine with more workers than time steps: the slices are solved together.

### Robustness

- **Validation** of the type and limits of every field, at construction and at each
  assignment, the same for all the classes; strict (`"3"` is not an int); a refused value
  leaves the object unchanged. Errors name the field, the limit and the value.
- **Explicit errors** in place of None, NaN or an unrelated `AttributeError`: required
  container, unsupported case, missing field, unknown attribute, v1 import.
- **Import errors are not hidden**: a method of v1 that could not be imported failed only when
  it was called.
- **No parent link**: an object copied or shared keeps its meaning; a method does not depend on
  where its object was put before.
- **Files**: every value is written and read exactly (NaN, infinity, complex, arrays, tuples...).
  The library is read only, the files of the user are never replaced nor deleted. A string of a field
  accepting strings (a library machine of `UseCase.machines`, a label of `solution_list`) is kept, not read
  as the name of a file.
- **Tests**: about 9000 fast tests (2 min), run on each push with the short FEMM tests (FEMM 5.0 built on
  Linux); coverage measured (80 % of the lines with all the tests but the very long and Elmer ones,
  `docs/v2/coverage.md`). Every class is checked with the same contract (creation, copy, save, load,
  limits), every converted GUI page too (empty, refused and valid value of each field); layout,
  imports, containers, names and content of the wheel are tested. No window, no dependence
  on the files of the user, same random values in every run; the tests write in a temporary folder, so two
  runs at the same time are possible.
- **No `eval` of data**: the header of a winding file (`WindingUD.import_from_csv`) and the indices of an axis
  (`SolutionData.get_axes_list`) are read as values (`ast.literal_eval`): code in a file is refused, not run.
  The functions given by their source (`lambda`, `.py` file) still run when a file is loaded, on purpose
  (`SECURITY.md`).
- The bugs of v1 fixed on the way are listed below.

### Maintainability

- **Python 3.11 to 3.14**, each supported until its end of life (README, API policy), Windows and Ubuntu, tested on each push (macOS: every week and on
  demand, to be confirmed by its first run). v1 had no CI in its repository.
- **Dependencies**: pydantic and orjson (maintained, widely used) replace generated code and four
  file formats; `h5py`, `cloudpickle`, `setuptools` and SciDataTool are not needed any more. v1
  installed SWAT-EM from a git repository when it was installed.
- **Unmaintained libraries in the package**: SciDataTool (now a sub-package with the same class
  system), SWAT-EM and SMOOT (`pyleecan._vendor`, licenses and local changes listed). One
  repository, one release, no version to keep compatible.
- **Docstrings** for every class, function, method and attribute (labels, colors, delays, signals...), and every
  module without classes, checked with the signatures by a test. A class summary describes it (the slots, holes and poles described by their shape, not by their name: `SlotW11`: "Semi-closed
  trapezoidal slot with wedge and rounded bottom corners (radius R1)"), the errors say when they are raised.
  A class summary is one line (PEP 257); the methods do not list `self` in their parameters (numpydoc; 1900
  entries of v1 removed).
- **FEMM commands of pyfemm** (official): the 610 copied wrappers of the handler are replaced by the
  functions of pyfemm, sending through the connection of each handler (`femm_handler.py`: 2800 -> 230 lines).
- **Citation**: `CITATION.cff` (the "Cite this repository" button of GitHub, the DOI of Zenodo at each release),
  validated by the CI, its version tested equal to the one of the package.
- **Contributors**: `CONTRIBUTING.md` (bug reports, changes, tests, CHANGELOG, AI agents), issue forms for the bugs
  and the features, template of pull request (test, CHANGELOG, public API), `SECURITY.md` (private report of a
  vulnerability; a file loaded can run a function it holds).
- **Coverage floor**: the fast tests cover 74 % of the lines; the CI fails below 72 % (`fail_under`).
- **pre-commit** (`uvx pre-commit install`): ruff (the version of `uv.lock`, the one of the CI, tested), TOML, YAML,
  conflict markers and end of files before each commit; the convention tests on demand.
- **One configuration file** (`pyproject.toml`): build (`uv`), dependencies locked (`uv.lock`),
  pytest, coverage, ruff, ty, tox.
- **Minimum versions tested**: a CI job installs the direct dependencies at the lowest versions of
  `pyproject.toml` (`uv sync --resolution lowest-direct`) and runs the fast tests. Dependabot proposes the new
  versions of the dependencies (`uv.lock`) and of the GitHub Actions every week, tested by the CI.
- **Less code**: a new field is one line in one file (v1: CSV file, generated module, GUI
  limits and texts); a converted GUI page is about 15 lines (v1: 170 to 370, and its
  generated limits).
- **External tools isolated**: FEMM, GMSH and PyVista each behind one object of
  `pyleecan.interfaces`, which FEMM 5.0 needs.
- **Optional dependencies**: an extra which is not installed is named by the error
  (`femm is needed: pip install pyleecan[femm]`).
- Guide of the code base (`CLAUDE.md`), migration tool and guide, plan and decisions in `docs/v2`.

### Bug fixes

Bugs of v1 fixed in v2.

Files and configuration:

- The machines and materials saved by the user in the pyleecan folder were deleted by a
  new version.
- The configuration file was written at each import: two processes importing pyleecan at the
  same time could read a truncated file.
- The log file grew without limit (84 MB seen): `pyleecan.log` is limited to 10 MiB, the previous one kept as
  `pyleecan.log.1`.
- Logging of the application: importing pyleecan removed the handlers of the root logger (`logging.basicConfig`
  done before was lost), each simulation closed every handler of the process (`dictConfig`), and the messages of
  pyleecan never reached the handlers of the application. Pyleecan now sets up its own loggers only: its messages
  are printed (and written in the log file) while the application has not configured logging, then given to its
  handlers, at the level of its root logger (no debug messages).
- Optimization (`OptiGenAlgNsga2Deap`, `OptiBayesAlgSmoot`): `Log file: <stdout>` printed in place of the log
  file; the start message of the Bayesian solver was always the short one (an error of its format, caught).

Machine, slots and windings:

- `LUTdq.comp_MTPA` below full load: the torque asked was computed again on each refined grid (the maximum of the
  smaller grid), so the point gave 7 to 10 % less torque than asked (Toyota Prius table: 175.3 N.m for 187.8 asked);
  near the voltage limit the refinement could leave the optimum. Now an optimization (below).
- `check_var` with a type given by its module (`"numpy.ndarray"`): always a `NameError` (the module imported
  was never named); the type is now imported and checked.
- `VentilationPolar.get_center`: the same wrong point for every duct (the radius `H0` added to an offset, the index of
  the duct missing); now the middle of each duct, where `build_geometry` places it.
- Plots of the machines, laminations, slots, holes (and the GUI): the equal aspect keeps the limits of the
  plot (`set_aspect("equal", adjustable="box")`); matplotlib ignored the y limits with a warning ("Ignoring
  fixed y limits to fulfill fixed data aspect").
- Legend of the windings (`LamSlotWind.plot`, `LamSlotMultiWind.plot`): an entry by phase and coil direction
  ("Stator Phase A +", "Stator Phase A -"), in the color of the phase with the motif of the direction, as the
  coils; it was a color by phase and two white "Phase +", "Phase -" entries (`machine/utils/phase_legend.py`).
- `Lamination.comp_surfaces`: `Syoke` subtracts the ventilations and notches (it was the whole lamination).
- `LamSquirrelCageMag.build_geometry`: the surfaces of every set of holes (only the last one was kept), and a
  rotor without hole builds (it was a `NameError`).
- `HoleMLSRPM`: masses of a machine (`AttributeError`, no `comp_surface_magnet_id`).
- `LamSlotMag.get_all_mag_obj` with `Brm20_matrix` only.
- `LamSlotWind.plot_winding` with more phases than colors: random colors were added to the configuration.
- A change of the colors in `config_dict` is seen by the next plot (read at the import in v1).
- `==`: an object with a NaN was not equal to its copy.
- Motor-CAD conversion from pyleecan: `TypeError` at the first material (not converted, logged), or without notch.
- `omp`: the second dictionary given was ignored; `rect_window`: wrong values.
- `InputFlux`: one import for each slice, Excel files (`TypeError`).
- DXF import: `TypeError` (keys of `surf_dict`).
- Elmer not found: clear error (`TypeError` in v1).
- `LamSlotMultiWind.plot_mmf_unit`, `SlotUD2.build_geometry_active`: arguments their base method
  does not take.
- `LamSquirrelCage.plot_schematics_scr`, `HoleM52R.plot_schematics`: the figure was not returned.
- `SlotW14`, `SlotW29` (unknown wedge type), `SlotW15` (inward slot), `HoleUD` (magnet which does not
  exist): None in place of an error.
- `BoreSinePole.get_bore_line`: `raise ()`, a `TypeError`.
- End windings out of a slot winding lamination: `AttributeError` in place of a warning.
- `magnetization_dict_offset` with a value: `ValueError` in the 12 hole classes using it.
- `plot_schematics(type_add_active=0)` of `HoleM51`, `HoleM57`, `HoleM58`, `HoleM60` to `HoleM63`
  removed the magnets of the machine.
- `Slot.plot`: color of the stator for a rotor; `Hole.plot(is_add_ref=True)`: `AttributeError`;
  `SlotM18_2.plot_schematics`: `H0` does not exist.
- `Machine.check`: infinite recursion for most machines, error without shaft, bars of `CondType22`
  refused; the checks of the laminations did not work in a class of the user.
- `Bore.plot`: color of the stator for a rotor.
- Assigning a field of a frozen user class: "float expected, float given" (`CheckTypeError`), now an
  `AttributeError` saying the field can't be changed.
- `MagElmer`: the material of the magnets written with a missing argument of its format (`IndexError`).
- `DataND.orthogonal_mp` of a field with more than 2 axes: an `IndexError` of the format of the message in place
  of the assertion; `norm_dict`: the key "speed" given twice.
- `Machine.plot_anim_rotor`: error with a lamination with holes; the animation was not returned, so it stopped
  once `plt.show()` returned (notebooks, interactive mode): it is returned, to be kept by the caller.
- `ImportMatrixXls(is_allsheets=True)`: read `file.xlsx` whatever the path, and failed.
- `Machine.check` refused valid machines: `SlotWLSRPM` (inverted check), one hole in a
  `LamSquirrelCageMag`, slots `SlotW28` filling the pitch (rounding), ventilation ducts between the
  holes, `CondType12` without conductor diameter. `SPMSM_002`: diameter with the insulation.
  `BMW_i3`, `TESLA_S`, `Stellantis_IPMSM_test`, `Stellantis_IPMSM_test_doubleV`: `Wins_cond` was
  the diameter of one wire; smallest circle holding the wires with their insulation (computed,
  not measured). `LSPM_001`: 2 pole pairs for the cage, as the stator.
- GUI: "draw in GMSH" always failed; a machine of a type the GUI does not know was a `ValueError`
  instead of the message; a simulation which fails raised a second error hiding the first one
  (now shown in a popup).
- GUI: an Excel file to import was left open (locked on Windows).
- GUI, DXF: the button to save the figure was an error; nothing to open without a file (error).
- GUI, materials: the table of the losses was always seen as modified, as it was compared with its
  transposition.
- GUI tools: the plot of a table without column names or which is not a curve, and the import of an
  Excel file with two columns without names, were errors; single selection of the
  `CheckableComboBox`; the viewer of a `MeshSolution` (`WMeshSolution`) was not up to date with it.
- SciDataTool, dBA with speed and order axes: frequencies `speed * 60 / order` instead of
  `speed / 60 * order`; frequencies of a time axis (`ValueError`).
- SciDataTool: gif animations, an error with matplotlib 3.10 or above (`tostring_rgb`), and the one
  of a `VectorField` by component, which took its first axis for the title; `None` as
  `normalizations` is stored as `{}`; a `DataPattern` without `rebuild_indices` had values in two
  dimensions; "You must set axes" instead of an error on `None`.
- Conversion to Motor-CAD: error for the ventilation ducts, `HoleM62` and notches of the rotor; the
  rule of the winding layers lost the result of the other rules.
- `ElecLUTdq`: a given `Irms_max` was an error (read from the input, which does not have it);
  `DriveWave.get_wave` with an output.
- `XOutput`: `pop`, `get_param_simu` (always an error), `print_memory` of a look-up table (infinite
  recursion).
- `MeshSolution.replace_solution`: infinite recursion; `MeshVTK.convert` to `MeshVTK`;
  `SliceModel.plot`.
- FEMM handler: `callfemm_noeval` (`TypeError`).
- `get_data_along("time=antiderivate")` of an anti-periodic signal: an offset (the mean over half a period) and
  a wrong first value (the integral over the half period); the antiderivative is now anti-periodic too.
- FFT (`comp_fftn`, `comp_ifftn`) with an even number of samples: the amplitude of the last frequency (Nyquist)
  was doubled, and the signal rebuilt from the spectrum was wrong (AGSF spectrum with 16 time steps).
- `PostPlot` with a get method needing the output (`elec.get_Is`): an error, the figure not drawn.
- Loading a file with an unknown class in a field typed `X | None`: a type error ("dict given") instead of the
  name of the class and of the field.
- FEMM: boundary conditions of the yoke side of the magnets without symmetry (an index not set).
- `MagFEMM` without sliding band: the drawn file (or the file of the user, with one worker) was replaced by the one of
  the last time step, the rotor turned: a simulation reusing it (`import_file`) started from a wrong position.
- Plots of a simulation with one time step (simulation page of the GUI): x axis with equal limits (a warning of matplotlib),
  `plot_2D_Data` when no axis has several values (`UnboundLocalError`); the "flux 3D FFT" plot of the GUI failed in v1 too.
- Pareto front of the genetic and Bayesian solvers: one color given as `c` (warning of matplotlib).
- `XOutput.plot_pareto(..., solver=solver)` (no parent link): it plots the data of this XOutput, the result of a
  `VarOpti` included (the solver kept another one).
- `MagFEMM` with several workers: air gap field shifted several times (`angle_stator_shift`), wrong files without sliding
  band, FEMM left open after an error. Without sliding band, the file of `import_file` is not replaced.
- Elmer `Section`: value with a comment; `make_ndarray_equal`.
- `LamH.set_Lmag`: hole with a missing magnet; `CondType12` without insulation thickness.
- `SlotW11.check`, `SlotW11_2.check`: a missing dimension was returned as a text, not read by the
  callers, in place of an error.
- `HoleMLSRPM.comp_volume_magnet`, `comp_mass_magnet`: magnet without length or density.
- `SurfLine.get_patches` without line; `Surface.draw_FEMM` without its dict.
- `SurfRing`: `comp_point_ref` (`TypeError`), `discretize` and `plot_lines` with circles;
  `SurfLine.scale` without reference point.
- `Arc.draw_FEMM`, arc above 180 deg: its properties were set on the wrong arcs (angle in degrees
  taken as radians).
- `Hole.plot`, arrows of the magnets: magnet surface which is not found.
- `Winding.export_to_csv`, `WindingUD.import_from_csv`: a default value that always failed.
- `SlotW16`, `HoleM50` without `H4`: valid values refused, depending on the rounding (so on the
  computer).
- Units in the class definitions: `SlotW12.H1`, `HoleM63.W0` ("m/rad"), `SlotW63.H1` ("m" for an
  angle), `Magnet.Lmag` (none).

Simulation:

- Time axis with one time step per period (`Nt_tot` equal to the number of (anti-)periods, the fidelity
  "fast"): the periodic axis keeps the step of the full one (`delta` of the symmetries, `get_axis_periodic`),
  instead of failing with "must provide delta for symmetries with one sample".
- `OutMag.store`: the torque of the model without its time axis (`time_Tem`) is not stored, as the Maxwell stress
  tensor one (a precedence of `or` / `and` built it on an axis None); a solution on the nodes without the
  `indice_node` axis: an explicit error in `get_meshsolution` (it was a `NameError`).
- Currents of a PWM voltage (`EEC_PMSM.solve_PWM`) with the default direction of the currents (`current_dir=-1`):
  each harmonic got the impedance of the one `2 * felec` away.
- `ElecLUTdq.run` with loss models, `EEC_SCIM` (`_comp_flux_mean`, `_comp_Lm_FEA`),
  `LUT.set_default_simulation`: calls of functions with other arguments.
- `OP.get_OP_array`, `OPMatrix.get_OP_array` without argument; warnings of `VarLoad.set_OP_array`.
- `ForceTensor`: `np.float` (removed from numpy), nodal forces added to a list which does not exist.
- `n2dqh` without phase direction: `TypeError` in place of an explicit error.
- None periodicity of the axes; `comp_mmf_unit` without `Na` or `Nt`.
- `Output.print_memory`: class not imported.
- Loss models without `coeff_dict`.

Material, converter and data:

- `ModelBH.fit_model`: smoothing without limit, extrapolation to `Hmax` only (undefined names).
- MotorCAD converter: unsupported slots, Wound_Space wedges (undefined names).
- `VectorField.get_harm_xyz_along` (missing import), `DataND.compare_along` and the two others
  (missing axis), `animate_as_gif` of a vector field (undefined name).
- `integrate_local`: wrong for a signal whose mean is not zero.
- Vector solutions with cylindrical components: error without axial component; axial and tangential
  components swapped; radial and normal fields computed from the cylindrical components as if
  they were cartesian.
- Plots of the data: figure without axes or axes without figure, logarithmic scales, stem plots
  (removed from matplotlib 3.9), 3D plots of axes which are not 3D.

GUI:

- Crashes when a page is closed (line edits deleted twice, replaced pages without parent).
- New slots and holes: fields which are not shown were empty (`is_bore`).
- H1 in meters: refused above pi/2 (slots 10, 13, 21).
- Slot 11: "constant tooth" added a wedge; slots 11 and 23: W1 and W2 did not follow the other
  fields.
- Slot 14 and 29: schematics of the wedge without wedge.
- Slot 63: angle in degrees stored as radians.
- Slots and holes without geometry (NaN, or an error that stopped the page) are refused.
- Notches: key without size accepted; unfinished notches lost when another one is removed.
- Magnets and holes: the page shown first did not ask to save.
- Holes: two equal holes edited together; removing a hole shifted the others; magnet shared by the
  holes added.
- Conductor 11 without insulation: fill factor and height could not be computed.
- Hole 51: error when a magnet is added again, no magnet in a LSPM.
- Hole 58: widths of the magnets set on the page, not on the hole.
- Hole 62: outputs not updated with W0; hole 63: area of the magnet.
- New SyRM: its first hole had magnets.
- Choosing a wedge material did not ask to save.
- Materials: error when E, G or the coefficient of Br is emptied; a value was rounded to the digits
  shown when its widget was visited.
- Simulation: run with an empty speed, current or temperature; error in the message when the
  machine can't be plotted.
- Lamination: a rotor without length took the one of the stator, even if it is not set.
- Dimensions: a shaft without diameter or a frame without width was accepted, then lost.
- Ventilations: values lost when another one is removed, angle lost with a new type.
- Bore shape: removed (or not) by the checkbox of the notches; error with an empty angle in
  degrees; a shape without geometry (NaN) was accepted.

### Known issues

- `Machine.check` refuses 14 of the 37 machines of the library (it never ran in v1 for most of them):
  machine or check to review. The GUI and the simulations do not call it.
- `InputForce`: never worked in v1 (it reads fields it does not have): `NotImplementedError`.
- `structural.Mode`: its methods never worked in v1 (missing fields): `NotImplementedError`.
- `EEC_SCIM._comp_Lm_FEA` is not finished, as in v1 (fields which do not exist): `NotImplementedError`.
- Bayesian optimization with the current `smt`.
- GUI: the page of the bores does not know `BoreLSRPM` and `BoreUD` (as in v1).
- Conversion pyleecan -> Motor-CAD: the materials are not converted; machines without frame or shaft refused.
- Python 3.11 on Linux: after several simulations run from the GUI, Python may abort when it ends
  (`bool_dealloc`, a C extension releases `True` or `False` once too often); the results are written
  before. The tests on Python 3.11 end without the shutdown of Python. Not seen from Python 3.12.
- The look-up table and long tests are not run in CI; the short FEMM tests run on Linux only (FEMM 5.0).
