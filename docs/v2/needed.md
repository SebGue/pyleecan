# `needed` removed: fields typed after the complete object

Asked by the maintainer (2026-12-03). `needed(value, name)` (`_core/check.py`) and the `needed_*` methods
(`lam.needed_slot()`, `out_elec.needed_OP()`...) raise a `ValueError` when an optional value is None. They
were added at the switch to type the code which reads the fields typed `X | None`: the CSV files of v1 did not
say which fields could be None, so many are optional although they are set in every complete object
(`LamSlot.slot` has the default `Slot()` and 78 `needed` calls). A developer does not think of calling
`needed` on a field: the types have to say what is always there.

Incomplete objects (files of v1, drafts of the GUI, converters) do not need the optional types:
`_core/incomplete.py` lets a field which is not optional hold None.

## Rules

1. **Field always set in a complete object**: typed `X`, with a default value or required; the calls removed.
2. **None has a meaning** (not given, not computed yet: `OutElec.OP` before the electrical model): the field
   stays optional; where the method cannot run without it, an explicit check in its body with a message saying
   what to do (`"run the electrical model first"`), not a generic one.
3. **Argument typed `X | None = None` passed to `needed`**: a required keyword-only argument (as the
   containers).
4. **Local value or return value typed `X | None`**: the return type of the function made exact (it raises
   instead of returning None), or an explicit check.

At the end `needed` and the `needed_*` methods are deleted, and a convention test keeps them out. A field made
required changes the constructor: CHANGELOG and migration tool.

## Steps

One commit per step, `ty` at zero and the tests of the package passing.

- [x] Inventory (this file, 2026-12-03): 1137 calls (571 `needed`, 566 `needed_*`).
- [x] `scidatatool` (2026-12-03): `axes` and `values` of `DataND` (and children), `Data1D.values`, `DataPattern.values`,
      `DataDual` (both domains, given together: `axes` and `values` are those of the domain used last),
      `DataLinspace.initial`, `NormVector.vector`, `NormFunc.function` required; the `needed_axes` and `needed_values`
      methods deleted. Kept optional: `Data1D.filter` (`get_filter_dict` raises `AxisError`), `final`, `step` and
      `number` of `DataLinspace` (`get_final_step`), the indices of `DataPattern` (no pattern). Base: a required field
      with a custom setter is validated then set through its setter; an incomplete object gets a placeholder of the
      type of the field during the validation (`_placeholder`), not `0.0`. Tests: `new` of `tests/data/objects.py`.
- [x] `machine`, `slot`, `geometry`, `material` (2026-12-03): `slot`, `winding`, `conductor`, `magnet`
      (`magnet_north`, `magnet_south`), `point_ref`, `Material.mag`, `LamSlotMulti.alpha`, `Lew_enforced` never None
      (the `needed_*` methods deleted); `BoreSinePole.delta_q` required. Finding: v1, the tests and the GUI used
      `slot`, `winding` or `magnet = None` for "absent": the class says it instead (`Lamination` without slot,
      `LamSlot` without winding or magnet), the drafts of the GUI use `set_empty`. Kind 2 kept optional with an
      explicit check (None in the library files): `struct.rho` (`Material.comp_mass`), `elec.alpha`, `alpha_Br`,
      `delta`, `Lfra`, `Wins_cond`, `coil_pitch`, `Lmag` (length of the lamination), the periodicity. Arguments
      made required: `Magnet.comp_length(lam=)`, `Winding.comp_length_endwinding(lam=)`. Exact returns:
      `get_pole_pair_number -> int` (`LamH` without hole raises), `Skew.comp_angle`. Bug found: `Syoke`.
- [x] `mesh` (2026-12-03): `field` of the solutions and of `ImportData` required; the arrays of `NodeMat` and
      `ElementMat`, `MeshSolution.group`, `Solution.label`, `OutLossModel.group` never None (empty by default);
      `needed_mesh` deleted. Kept optional with an explicit check: `ElementMat.ref_element`, `MeshVTK.path`, the
      axes of `SolutionMat`. Base: the placeholder of a model field (incomplete object) is built without its custom
      setters; `empty_all` leaves the fields whose None is the default.
- [x] `output` (2026-12-03): all kind 2 (values computed by the simulation): an explicit check where a method
      cannot run without it, saying what to run (`OutElec.OP`, the `axes_dict`, `OutMag.meshsolution`,
      `Phi_wind`, the periodicities, `current_dir`, `phase_dir`, `loss_density`, the grid of `LUTdqGrid`); where the
      value is optional (`OutMag.clean` without internal output, `Pem_av` without speed), nothing is raised. A
      None in `XOutput.output_list` is a failed simulation (`stop_if_error=False`): `XOutput.get_output(index)`
      raises saying so. `OutElec.needed_OP` is kept for the next step (its callers are there).
- [x] `simulation`, `electrical`, `magnetics`, `loss`, `force` (2026-12-03): `Input.needed_OP` and
      `OutElec.needed_OP` deleted. Kind 1: `Simulation.layer` (0, the top simulation: it was set at the run),
      `ForceTensor.tensor` and `Loss.model_dict` (empty dict). Kind 2 with an explicit check
      (`FieldMissingError`, now a `ValueError`, or the error of the module): `Input.OP` and `VarLoad.OP_matrix`
      (given by the user, often after the constructor: `VarLoadCurrent()` then `set_OP_matrix`), `EEC.OP` and the
      parameters of the circuits (set by the electrical model, `comp_parameters`), `Id_min`... of `ElecLUTdq`
      (given by `Irms_max` at the run), the slices of `SliceModel`, `InputFlux.B_dict`, `VarOpti.solver`,
      `ParamExplorer.setter` (kept optional: a `ParamExplorer` of an `XOutput` stores values without setter),
      `OutGeo.per_a`, `per_t_S`, the density of a lamination. Rule added: a value set by the code just before
      (by `InputVoltage.gen_input`, given with another one in a tuple, `stop_if_error=True`) is an `assert` with
      a comment, as the existing ones of `EEC`, not a message for the user. Exact returns: `OutMag.get_meshsolution`
      raises without mesh solution, `comp_coeff` of the loss models returns the coefficients (fits only the
      missing ones: the loss data are read only then). Kept optional: `LUTdq.get_Phi_dqh_mag_mean` (None: no
      open-circuit point, checked by its callers). Behaviour: `LossModelMagnet.comp_kseg` with `Lmag` None uses
      the length of the lamination (`Magnet.comp_length`), `LossModelBertotti.comp_loss_time` fits `alpha_B`
      when it is not given.
- [x] `interfaces`, `gui`, `optimization`, `use_case`, `post`, `structural`, `import_data` (2026-12-03):
      `Convert.needed_machine` deleted; `Convert.machine` stays kind 2 (set by `convert_to_P`/`convert_to_other`):
      each method reads it in a local with a `ConvertionError` saying how to set it, rather than an argument of
      about 60 methods. Kind 1: `RuleSimple.P_obj_path`, `other_key_list`, `RuleEquation.param`, `equation`,
      `UseCaseLUT.Id`, `Iq` (required in the constructor), `ImportGenPWM.Vdc1` (2). Kind 2: the FEMM handle
      (`FEMMError`: typed `Any`, so `ty` did not see the removed checks: restored by hand), the resistivity of
      a conductor in FEMM, the material values of `StructElmer`, `PostPlot.method`. Optimization: setters and
      keepers asserted after `check_optimization_input`; `DataKeeper.keeper` stays optional. GUI: asserts for
      the values set by the windows (DXF, notch, bore, Excel import), empty arrays instead of None in `DXF_Hole`,
      the bore radius of the first point in `DXF_Slot` without lamination, zero skew angles when `comp_angle`
      failed.
- [x] `needed` and the `needed_*` methods deleted, convention test (2026-12-03):
      `tests/conventions/test_needed.py` refuses a call, an import or a definition of `needed` or of a
      `needed_*` function (except the class methods of the GUI pages `needed_fields`, `needed_insulation`).

## Inventory

Made with a script (`ast`) on 2026-12-03: each call resolved to the field it reads (`self.x` from the class,
`obj.x` from the classes which have a field `x`: `?.x` when there are several). The kind is a proposal,
checked with the code at each step.

### Kind 1: always set in a complete object (field typed `X`, calls removed)

55 targets, 364 calls.

| Field | Calls | Type | Proposal | Packages |
|---|---:|---|---|---|
| `LamSlot.slot` | 78 | `Slot \| None` | default `Slot()` | interfaces, loss, machine |
| `DataND.axes` | 57 | `list[Data] \| None` | always set in a complete object | scidatatool |
| `LamSlotWind.winding` | 41 | `Winding \| None` | default `Winding()` | machine |
| `Surface.point_ref` | 20 | `Complex \| None` | default `0j` | geometry, gui, machine, slot |
| `Winding.conductor` | 15 | `Conductor \| None` | default `Conductor()` | interfaces, machine |
| `LamSlotMag.magnet` | 12 | `Magnet \| None` | default `Magnet()` | loss, machine |
| `SolutionVector.field` | 9 | `VectorField \| None` | always set in a complete object | mesh |
| `Magnet.Lmag` | 8 | `float \| None` | default `0.95` | loss, machine |
| `Data1D.values` | 8 | `NDArray \| None` | always set in a complete object | scidatatool |
| `MeshSolution.mesh` | 7 | `Mesh` | default `Mesh()` | mesh |
| `NodeMat.coordinate` | 5 | `NDArray \| None` | always set in a complete object | mesh |
| `NodeMat.indice` | 5 | `NDArray \| None` | always set in a complete object | mesh |
| `DataKeeper.keeper` | 5 | `Callable[..., Any] \| None` | always set in a complete object | optimization |
| `OutLossModel.group` | 5 | `str \| None` | always set in a complete object | output |
| `DataND.values` | 5 | `NDArray \| None` | always set in a complete object | scidatatool |
| `LamSlotMagNS.magnet_north` | 4 | `Magnet \| None` | default `Magnet()` | machine |
| `LamSlotMultiWind.winding` | 4 | `Winding \| None` | default `Winding()` | machine |
| `MeshSolution.group` | 4 | `dict[str, Any] \| None` | always set in a complete object | mesh |
| `SolutionData.field` | 4 | `DataND \| None` | always set in a complete object | mesh |
| `OutLossModel.name` | 4 | `str` | always set in a complete object | output |
| `DataPattern.values` | 4 | `NDArray \| None` | always set in a complete object | scidatatool |
| `RuleEquation.param` | 4 | `list[Any] \| None` | always set in a complete object | interfaces |
| `LamSlotMagNS.magnet_south` | 3 | `Magnet \| None` | default `Magnet()` | machine |
| `DataPattern.unique_indices` | 3 | `list[Any] \| None` | always set in a complete object | magnetics, scidatatool |
| `ElementMat.connectivity` | 3 | `NDArray \| None` | always set in a complete object | mesh |
| `ElementMat.indice` | 3 | `NDArray \| None` | always set in a complete object | mesh |
| `ParamExplorer.setter` | 3 | `Callable[..., Any] \| None` | always set in a complete object | optimization, output |
| `NormVector.vector` | 3 | `NDArray \| None` | always set in a complete object | scidatatool |
| `DraftPage.fields` | 3 | `tuple` | always set in a complete object | gui |
| `ImportData.field` | 2 | `Import \| None` | always set in a complete object | import_data |
| `Winding.coil_pitch` | 2 | `int \| None` | default `1` | machine |
| `MatMagnetics.alpha_Br` | 2 | `float \| None` | default `0` | material |
| `ModelBH.delta` | 2 | `float \| None` | default `100` | material |
| `ElementMat.ref_element` | 2 | `RefElement \| None` | always set in a complete object | mesh |
| `DataKeeper.result` | 2 | `list[Any]` | default `Field(default_factory=list)` | output |
| `RuleSimple.P_obj_path` | 2 | `str \| None` | always set in a complete object | interfaces |
| `RuleSimple.other_key_list` | 2 | `list[Any] \| None` | always set in a complete object | interfaces |
| `CondPage.insulation` | 2 | `tuple` | always set in a complete object | gui |
| `DriveWave.wave` | 1 | `Import` | default `Import()` | electrical |
| `ImportGenPWM.Vdc1` | 1 | `float \| None` | default `2` | import_data |
| `CondType12.Wins_cond` | 1 | `float \| None` | default `0.015` | machine |
| `EndWinding.Lew_enforced` | 1 | `float \| None` | default `0` | machine |
| `Frame.Lfra` | 1 | `float \| None` | default `0.35` | machine |
| `Material.mag` | 1 | `MatMagnetics \| None` | default `MatMagnetics()` | material |
| `MatElectrical.alpha` | 1 | `float \| None` | default `0` | material |
| `SolutionMat.field` | 1 | `NDArray \| None` | always set in a complete object | mesh |
| `OptiSolver.xoutput` | 1 | `XOutput` | default `XOutput()` | optimization |
| `DataDual.axes_dt` | 1 | `list[Data] \| None` | always set in a complete object | scidatatool |
| `DataDual.axes_df` | 1 | `list[Data] \| None` | always set in a complete object | scidatatool |
| `DataPattern.rebuild_indices` | 1 | `list[Any] \| None` | always set in a complete object | scidatatool |
| `NormFunc.function` | 1 | `Callable[..., Any] \| None` | always set in a complete object | scidatatool |
| `Section.id` | 1 | `int \| None` | always set in a complete object | structural |
| `MatStructural.Ex` | 1 | `float \| None` | default `215000000000.0` | structural |
| `MatStructural.nu_xy` | 1 | `float \| None` | default `0.3` | structural |
| `RuleEquation.equation` | 1 | `str \| None` | always set in a complete object | interfaces |

### Kind 2: None has a meaning (kept optional; explicit check where it is a precondition)

124 targets, 661 calls.

| Field | Calls | Type | Proposal | Packages |
|---|---:|---|---|---|
| `Convert.machine` | 149 | `Machine \| None` | set by the conversion; argument of the methods instead? | interfaces |
| `?.OP (EEC, Input, OutElec)` | 48 | | review | electrical, loss, magnetics, output, simulation, structural |
| `?.group (ForceTensor, LossModel, MeshSolution, OutLossModel)` | 31 | | review | loss, output |
| `Input.OP` | 28 | `_field_type_OP \| None` | review: required for the inputs which use it | simulation |
| `EEC.OP` | 27 | `_field_type_OP \| None` | set at the run | electrical |
| `?.winding (LamSlotMultiWind, LamSlotWind)` | 21 | | review | interfaces, machine |
| `?.pole_pair_number` | 20 | | lamination without poles | machine |
| `?.axes (DataND, ImportData)` | 17 | | review | magnetics, mesh, output, scidatatool |
| `OutElec.OP` | 17 | `_field_type_OP \| None` | set at the run | output |
| `?.rho (MatElectrical, MatStructural)` | 16 | | review | interfaces, loss, machine, structural |
| `?.mag (Material, Output, Simu1, UseCase)` | 15 | | review | interfaces, loss, machine, magnetics |
| `LamSlotMulti.alpha` | 13 | `NDArray \| None` | review: angles of the slots, needed by the lamination | machine |
| `?.N0 (OP, OPMatrix, UseCaseLUT)` | 10 | | review | electrical, loss, simulation, structural |
| `?.per_a (InputFlux, OutGeo, OutGeoLam, Winding)` | 10 | | review | loss, magnetics, output |
| `OutMag.axes_dict` | 10 | `dict[str, Data] \| None` | output not computed | output |
| `?.axes_dict (OutElec, OutForce, OutGeo, OutLoss, OutMag, OutStruct)` | 7 | | review | gui, output, simulation |
| `?.field (ImportData, SolutionData, SolutionMat, SolutionVector, _FieldRecord)` | 6 | | review | import_data, mesh, output |
| `OutElec.axes_dict` | 6 | `dict[str, Data] \| None` | output not computed | output |
| `OutLossModel.loss_density` | 6 | `NDArray \| None` | output not computed | output |
| `?.values (Data1D, DataND, DataPattern, RequestedAxis, UseCaseResult)` | 6 | | review | gui, scidatatool |
| `EEC.R1` | 5 | `float \| None` | computed value or optional input: review | electrical |
| `?.line2point` | 5 | | review | gui |
| `?.elec (Material, Output, Simu1, UseCase)` | 4 | | review | electrical, output, simulation |
| `LossModelBertotti.k_hy` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelBertotti.k_ed` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelBertotti.k_ex` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelSteinmetz.k_hy` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelSteinmetz.k_ed` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelSteinmetz.alpha_f` | 4 | `float \| None` | computed value or optional input: review | loss |
| `LossModelSteinmetz.alpha_B` | 4 | `float \| None` | computed value or optional input: review | loss |
| `?.label (ElmerResultsVTU, MeshSolution, Solution, Surface)` | 4 | | review | mesh, output |
| `Data1D.filter` | 4 | `dict[str, Any] \| None` | optional filter | scidatatool |
| `EEC_PMSM.Phid` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_PMSM.Phiq` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `OP.felec` | 3 | `float \| None` | computed value or optional input: review | electrical, output |
| `ElecLUTdq.Id_min` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `ElecLUTdq.Id_max` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `ElecLUTdq.Iq_min` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `ElecLUTdq.Iq_max` | 3 | `float \| None` | computed value or optional input: review | electrical |
| `LossModelBertotti.alpha_B` | 3 | `float \| None` | computed value or optional input: review | loss |
| `LamSlotM.Brm20_matrix` | 3 | `NDArray \| None` | review | machine |
| `OutLoss.axes_dict` | 3 | `dict[str, Data] \| None` | output not computed | output |
| `OutMag.B` | 3 | `VectorField \| None` | output not computed | output |
| `DataLinspace.step` | 3 | `float \| None` | final or step given | scidatatool |
| `VarLoad.OP_matrix` | 3 | `OPMatrix \| None` | review: required by a VarLoad | simulation |
| `?.HandleToFEMM` | 3 | | review | interfaces |
| `?.point2line` | 3 | | review | gui |
| `?.dxf_gui` | 3 | | review | gui |
| `EEC_PMSM.Phid_mag` | 2 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_PMSM.Phiq_mag` | 2 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_PMSM.Ld` | 2 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_PMSM.Lq` | 2 | `float \| None` | computed value or optional input: review | electrical |
| `?.current_dir (ImportGenPWM, InputVoltage, OutElec)` | 2 | | review | electrical, simulation |
| `EEC_SCIM.I1` | 2 | `Complex \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.R2` | 2 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.I2` | 2 | `Complex \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.Lm_table` | 2 | `NDArray \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.Im_table` | 2 | `NDArray \| None` | computed value or optional input: review | electrical |
| `?.indice (ElementMat, NodeMat, SolutionMat)` | 2 | | review | force |
| `?.meshsolution (OutForce, OutLoss, OutMag, OutStruct)` | 2 | | review | loss, output |
| `BoreSinePole.delta_q` | 2 | `float \| None` | computed value or optional input: review | machine |
| `Skew.angle_list` | 2 | `list[Any] \| None` | computed by comp_angle | gui, machine |
| `OutGeo.per_t_S` | 2 | `int \| None` | computed value or optional input: review | magnetics, output |
| `SliceModel.angle_stator` | 2 | `NDArray \| None` | computed value or optional input: review | magnetics, simulation |
| `OutMag.Phi_wind_slice` | 2 | `dict[str, DataND] \| None` | computed value or optional input: review | output |
| `?.normalizations (Data, ImportData)` | 2 | | review | output |
| `?.is_antiper_a (InputFlux, MeshMat, OutGeo, OutGeoLam)` | 2 | | review | output |
| `OutElec.current_dir` | 2 | `int \| None` | computed value or optional input: review | output |
| `DataLinspace.final` | 2 | `float \| None` | final or step given | scidatatool |
| `DataLinspace.initial` | 2 | `float \| None` | review | scidatatool |
| `SliceModel.angle_rotor` | 2 | `NDArray \| None` | computed value or optional input: review | simulation |
| `Simulation.layer` | 2 | `int \| None` | computed value or optional input: review | simulation |
| `LUTdqGrid.phidm` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.K21Z` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.U1` | 1 | `Complex \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.K21I` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.Lm` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.L1` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.L2` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `EEC_SCIM.Rfe` | 1 | `float \| None` | computed value or optional input: review | electrical |
| `Electrical.eec` | 1 | `EEC \| None` | computed value or optional input: review | electrical |
| `?.eec (Electrical, OutElec)` | 1 | | review | electrical |
| `?.var_simu (Simulation, UseCase, VarSimu)` | 1 | | review | electrical |
| `ForceTensor.tensor` | 1 | `dict[str, Any] \| None` | computed value or optional input: review | force |
| `Loss.model_dict` | 1 | `dict[str, LossModel] \| None` | computed value or optional input: review | loss |
| `?.coeff_dict (LossModel, OutLossModel)` | 1 | | review | loss |
| `?.Pem_av (OutElec, OutMag)` | 1 | | review | loss |
| `OutLossModel.scalar_value` | 1 | `float \| None` | output not computed | loss |
| `?.alpha (Bore, LamSlotMulti, MatElectrical, MatHT, NotchEvenDist)` | 1 | | review | machine |
| `Skew.z_list` | 1 | `list[Any] \| None` | computed by comp_angle | machine |
| `Magnetics.Slice_enforced` | 1 | `SliceModel \| None` | computed value or optional input: review | magnetics |
| `?.angle_rotor (SliceModel, _TimeSteps)` | 1 | | review | magnetics |
| `MagLUT.LUT_enforced` | 1 | `LUT \| None` | computed value or optional input: review | magnetics |
| `MeshVTK.surf` | 1 | `PolyData \| None` | computed value or optional input: review | mesh |
| `MeshVTK.path` | 1 | `str \| None` | computed value or optional input: review | mesh |
| `LUTdqGrid.Id` | 1 | `NDArray \| None` | computed value or optional input: review | output |
| `LUTdqGrid.Iq` | 1 | `NDArray \| None` | computed value or optional input: review | output |
| `OutGeo.per_t_R` | 1 | `int \| None` | computed value or optional input: review | output |
| `OutGeo.is_antiper_t_R` | 1 | `bool \| None` | computed value or optional input: review | output |
| `OutGeo.is_antiper_t_S` | 1 | `bool \| None` | computed value or optional input: review | output |
| `OutMag.internal` | 1 | `OutInternal \| None` | computed value or optional input: review | output |
| `OutMag.Phi_wind` | 1 | `dict[str, DataND] \| None` | computed value or optional input: review | output |
| `OutMag.meshsolution` | 1 | `MeshSolution \| None` | computed value or optional input: review | output |
| `PostPlot.method` | 1 | `str \| None` | computed value or optional input: review | post |
| `InputFlux.B_dict` | 1 | `dict[str, Any] \| None` | computed value or optional input: review | simulation |
| `OPMatrix.N0` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Id_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Iq_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Tem_av_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Pem_av_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Ud_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.Uq_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `OPMatrix.If_ref` | 1 | `NDArray \| None` | computed value or optional input: review | simulation |
| `SliceModel.z_list` | 1 | `list[Any] \| None` | computed value or optional input: review | simulation |
| `VarOpti.solver` | 1 | `OptiSolver \| None` | computed value or optional input: review | simulation |
| `UseCaseLUT.Id` | 1 | `NDArray \| None` | computed value or optional input: review | use_case |
| `UseCaseLUT.Iq` | 1 | `NDArray \| None` | computed value or optional input: review | use_case |
| `?.point_coord` | 1 | | review | gui |
| `?.lam` | 1 | | review | gui |
| `?.datas` | 1 | | review | gui |
| `?.wimport_excel` | 1 | | review | gui |
| `?.int_row_list` | 1 | | review | gui |
| `?.bore_win` | 1 | | review | gui |
| `?.notches_win` | 1 | | review | gui |

### Kind 3: argument typed `X | None = None` (required keyword-only argument)

1 targets, 32 calls.

| Call | Function | File |
|---|---|---|
| `lam` | `comp_skin_effect_inductance` | `machine/conductor.py:168` |
| `lam` | `comp_skin_effect_inductance` | `machine/conductor.py:173` |
| `winding` | `comp_skin_effect_inductance` | `machine/conductor.py:178` |
| `lam` | `comp_skin_effect_resistance` | `machine/conductor.py:259` |
| `winding` | `comp_skin_effect_resistance` | `machine/conductor.py:264` |
| `machine` | `build_geometry_bar` | `machine/frame_bar.py:107` |
| `lam` | `comp_pattern` | `machine/skew.py:256` |
| `machine` | `comp_pattern` | `machine/skew.py:256` |
| `lam` | `comp_length_endwinding` | `machine/winding.py:443` |
| `Is` | `solve_FEA` | `magnetics/mag_elmer.py:477` |
| `output` | `get_electrical` | `output/out_elec.py:177` |
| `output` | `get_Jrms` | `output/out_elec.py:402` |
| `output` | `get_meshsolution` | `output/out_loss.py:146` |
| `output` | `get_loss_scalar` | `output/out_loss_model.py:290` |
| `felec` | `get_loss_scalar` | `output/out_loss_model.py:293` |
| `normalization` | `get_values` | `scidatatool/data_1d.py:340` |
| `normalization` | `get_values` | `scidatatool/data_1d.py:379` |
| `normalization` | `get_values` | `scidatatool/data_linspace.py:301` |
| `normalization` | `get_values` | `scidatatool/data_linspace.py:340` |
| `save_path` | `export_along` | `scidatatool/data_nd.py:1329` |
| `z_min` | `plot_3D_Data` | `scidatatool/data_nd.py:3666` |
| `save_path` | `plot_2D_Data_Animated` | `scidatatool/vector_field.py:2267` |
| `fig` | `plot_2D_Data_Animated` | `scidatatool/vector_field.py:2268` |
| `ax` | `plot_2D_Data_Animated` | `scidatatool/vector_field.py:2347` |
| `Nt` | `filter_spectral_leakage` | `scidatatool/utils/filter_spectral_leakage.py:110` |
| `dt` | `filter_spectral_leakage` | `scidatatool/utils/filter_spectral_leakage.py:110` |
| `axis_data` | `read_input_strings` | `scidatatool/utils/parser.py:115` |
| `mesh_pv` | `plot_mesh_field` | `interfaces/pyvista/pv_plotter_pyleecan.py:150` |
| `field` | `plot_mesh_field` | `interfaces/pyvista/pv_plotter_pyleecan.py:151` |
| `other_unit_dict` | `other_to_P` | `interfaces/motorcad/utils/winding_layer.py:38` |
| `idx_vent` | `s_add` | `gui/dialog/d_machine_setup/dav_duct/dav_duct.py:125` |
| `idx_notch` | `s_add` | `gui/dialog/d_machine_setup/d_notch_tab/d_notch_tab.py:140` |

### Kind 4: local value or return value typed `X | None` (return type or explicit check)

1 targets, 80 calls.

| Call | Function | File |
|---|---|---|
| `sym` | `_comp_flux_mean` | `electrical/eec_scim.py:133` |
| `LUT.get_Phi_dqh_mag_mean()` | `solve_MTPA` | `electrical/elec_lut_dq.py:525` |
| `LUT.get_Phi_dqh_mag_mean()` | `solve_power` | `electrical/elec_lut_dq.py:811` |
| `output.mag.get_meshsolution()` | `comp_all_losses` | `loss/loss.py:93` |
| `output.mag.get_meshsolution()` | `comp_axes` | `loss/loss.py:153` |
| `output.mag.get_meshsolution()` | `run` | `loss/loss.py:199` |
| `scalar` | `run` | `loss/loss_fea.py:349` |
| `loss_overall` | `run` | `loss/loss_fea.py:396` |
| `output.mag.get_meshsolution()` | `comp_loss` | `loss/loss_model_bertotti.py:183` |
| `hole0.get_magnet_dict()['magnet_0']` | `comp_kseg` | `loss/loss_model_magnet.py:71` |
| `hole0.get_magnet_dict()['magnet_0']` | `comp_loss` | `loss/loss_model_magnet.py:152` |
| `output.mag.get_meshsolution()` | `comp_loss` | `loss/loss_model_magnet.py:207` |
| `hole0.get_magnet_dict()['magnet_0']` | `comp_loss_freq` | `loss/loss_model_magnet.py:390` |
| `hole0.get_magnet_dict()['magnet_0']` | `comp_loss_time` | `loss/loss_model_magnet.py:512` |
| `output.mag.get_meshsolution()` | `comp_loss` | `loss/loss_model_proximity.py:106` |
| `k_p` | `comp_loss_time` | `loss/loss_model_proximity.py:342` |
| `output.mag.get_meshsolution()` | `comp_loss` | `loss/loss_model_steinmetz.py:189` |
| `shape_obj` | `build_radius_lines` | `machine/lamination.py:640` |
| `shape_obj` | `build_radius_lines` | `machine/lamination.py:661` |
| `self.get_pole_pair_number()` | `needed_pole_pair_number` | `machine/lamination.py:1632` |
| `per_a` | `comp_periodicity_spatial` | `machine/lam_slot_wind.py:755` |
| `pera_s` | `comp_periodicity_spatial` | `machine/machine.py:626` |
| `pera_r` | `comp_periodicity_spatial` | `machine/machine.py:627` |
| `pert_S` | `comp_periodicity_time` | `machine/machine.py:674` |
| `pert_R` | `comp_periodicity_time` | `machine/machine.py:675` |
| `pera` | `plot` | `machine/machine.py:1157` |
| `rate` | `comp_angle` | `machine/skew.py:115` |
| `magnet_0` | `solve_FEA` | `magnetics/mag_elmer.py:749` |
| `B_elem` | `solve_slice` | `magnetics/mag_femm.py:950` |
| `H_elem` | `solve_slice` | `magnetics/mag_femm.py:951` |
| `mu_elem` | `solve_slice` | `magnetics/mag_femm.py:952` |
| `A_node` | `solve_slice` | `magnetics/mag_femm.py:953` |
| `groups` | `solve_slice` | `magnetics/mag_femm.py:955` |
| `A_elem` | `solve_slice` | `magnetics/mag_femm.py:956` |
| `meshi` | `solve_worker` | `magnetics/mag_femm.py:1327` |
| `indices` | `get_connectivity` | `mesh/element_mat.py:136` |
| `connectivity` | `get_connectivity` | `mesh/element_mat.py:139` |
| `element.get_connectivity(index)` | `get_element` | `mesh/mesh_mat.py:419` |
| `self.element_dict[key].get_connectivity()` | `interface` | `mesh/mesh_mat.py:700` |
| `other_mesh.element_dict[key].get_connectivity()` | `interface` | `mesh/mesh_mat.py:703` |
| `axis_name` | `get_solution` | `mesh/solution_mat.py:165` |
| `axis_size` | `get_solution` | `mesh/solution_mat.py:188` |
| `OPM` | `get_OP_array` | `output/lut.py:60` |
| `self.output_list[0]` | `get_phase_dir` | `output/lut.py:97` |
| `self.output_list[ii]` | `get_Phi_dqh_mag` | `output/lut_dq.py:170` |
| `self.output_list[ii]` | `get_Phi_dqh_mag` | `output/lut_dq.py:174` |
| `self.output_list[0]` | `get_Phi_dqh_mean` | `output/lut_dq.py:251` |
| `self.output_list[ii]` | `get_Phi_dqh_mean` | `output/lut_dq.py:254` |
| `self.output_list[ii]` | `get_Phi_dqh_mean` | `output/lut_dq.py:267` |
| `self.output_list[ii]` | `get_Phi_dqh_mean` | `output/lut_dq.py:284` |
| `Phi_dqh_mag` | `interp_Phi_dqh` | `output/lut_dq.py:348` |
| `out1` | `interp_Ploss_dqh` | `output/lut_dq.py:438` |
| `out1` | `interp_Ploss_dqh` | `output/lut_dq.py:443` |
| `self.output_list[0]` | `interp_Ploss_dqh` | `output/lut_dq.py:453` |
| `out` | `interp_Ploss_dqh` | `output/lut_dq.py:458` |
| `self.output_list[0]` | `interp_Tem_rip_dqh` | `output/lut_dq.py:556` |
| `out` | `interp_Tem_rip_dqh` | `output/lut_dq.py:561` |
| `getattr(self, name)` | `interp` | `output/lut_dq_grid.py:115` |
| `LUT_dq.get_Phi_dqh_mag_mean()` | `set_from_LUTdq` | `output/lut_dq_grid.py:158` |
| `self.mag.get_meshsolution()` | `plot_B_mesh` | `output/output.py:704` |
| `phase_dir` | `store` | `output/out_elec.py:561` |
| `other_group` | `__add__` | `output/out_loss_model.py:104` |
| `other_name` | `__add__` | `output/out_loss_model.py:105` |
| `other_group` | `__radd__` | `output/out_loss_model.py:153` |
| `other_name` | `__radd__` | `output/out_loss_model.py:154` |
| `other_group` | `__rsub__` | `output/out_loss_model.py:203` |
| `other_name` | `__rsub__` | `output/out_loss_model.py:204` |
| `other_group` | `__sub__` | `output/out_loss_model.py:252` |
| `other_name` | `__sub__` | `output/out_loss_model.py:253` |
| `output.mag.get_meshsolution()` | `get_mesh_solution` | `output/out_loss_model.py:360` |
| `axes_dict` | `get_mesh_solution` | `output/out_loss_model.py:365` |
| `obj` | `print_memory` | `output/xoutput.py:606` |
| `out` | `run` | `post/post_lut.py:65` |
| `save_names` | `get_along` | `scidatatool/data_nd.py:1692` |
| `axes` | `get_axes` | `scidatatool/vector_field.py:374` |
| `setter` | `generate_simulation_list` | `simulation/var_param_sweep.py:126` |
| `xoutput_ref` | `run` | `simulation/var_simu.py:795` |
| `magnet` | `get_hole` | `gui/dxf/dxf_hole.py:520` |
| `old_path` | `rename_material` | `gui/dialog/d_mat_lib/d_mat_lib.py:356` |
| `self.g_bar.layout()` | `show_bar` | `gui/dialog/d_machine_setup/s_bar/s_bar.py:218` |
