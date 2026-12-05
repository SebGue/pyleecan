from __future__ import annotations

from typing import TYPE_CHECKING, Any, Literal, cast

import numpy as np
from pydantic import Field

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.loss.loss_model import LossModel
from pyleecan.loss.utils.axes import comp_loss_axes
from pyleecan.loss.utils.models import get_loss_models_mag
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.output.out_loss import LossName
from pyleecan.simulation.slice_model import SliceModel

if TYPE_CHECKING:
    from pyleecan.machine.machine import Machine
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data
    from pyleecan.scidatatool.data_pattern import DataPattern
    from pyleecan.simulation.simulation import Simulation


class Magnetics(PyleecanModel):
    """Magnetic module abstract object.

    Attributes
    ----------
    is_remove_slotS : bool, default False
        True to artificially remove stator slotting effects in permeance mmf calculations
    is_remove_slotR : bool, default False
        True to artificially remove rotor slotting effects in permeance mmf calculations
    is_remove_ventS : bool, default False
        True to artificially remove the ventilations duct of the stator
    is_remove_ventR : bool, default False
        True to artificially remove the ventilations duct of the rotor
    is_mmfs : bool, default True
        True to compute the stator magnetomotive force / stator armature magnetic field
    is_mmfr : bool, default True
        True to compute the rotor magnetomotive force / rotor magnetic field
    type_BH_stator : int, default 0, minimum 0, maximum 2
        0 to use the B(H) curve, 1 to use linear B(H) curve according to mur_lin, 2 to enforce infinite permeability (mur_lin =100000)
    type_BH_rotor : int, default 0, minimum 0, maximum 2
        0 to use the B(H) curve, 1 to use linear B(H) curve according to mur_lin, 2 to enforce infinite permeability (mur_lin =100000)
    is_periodicity_t : bool, default False
        True to compute only on one time periodicity (use periodicities defined in axes_dict[time])
    is_periodicity_a : bool, default False
        True to compute only on one angle periodicity (use periodicities defined in axes_dict[angle])
    angle_stator_shift : float, default 0
        Shift angle to appy to the stator in magnetic model [rad]
    angle_rotor_shift : float, default 0
        Shift angle to appy to the rotor in magnetic model [rad]
    logger_name : str, default "Pyleecan.Magnetics"
        Name of the logger to use
    Slice_enforced : SliceModel or None, default None
        Enforce slice model to account for skew
    Nslices_enforced : int or None, default None
        To enforce number of slices in slice model
    type_distribution_enforced : str or None, default None
        To enforce type of slice distribution to use for rotor skew if linear and continuous ("uniform", "gauss", "user-defined")
    is_current_harm : bool, default True
        False To compute only the airgap flux from fundamental current harmonics
    T_mag : float, default 20
        Permanent magnet temperature to adapt magnet remanent flux density [deg Celsius]
    is_periodicity_rotor : bool, default False
        True to consider rotor periodicity over time instead of stator
    is_get_meshsolution : bool, default False
        To save FEA and mesh for latter post-procesing
    type_torque : {'MST', 'model'}, default "MST"
        Torque: "MST" the Maxwell stress tensor in the air gap, from the air gap flux density (``OutMag.comp_torque_MT``, every model), "model" the one of the solver (FEMM: weighted stress tensor on the rotor; Elmer: torque of the rotor group)
    loss_dict : {LossModel}, default {}
        Loss models of the losses computed from the magnetic fields ("stator core", "rotor core", "rotor magnets", "stator proximity") by name, after the models of the simulation (``comp_losses``, in ``OutLoss.loss_dict``); they need the mesh solution: computed, kept with ``is_get_meshsolution``
    """

    is_remove_slotS: bool = False
    is_remove_slotR: bool = False
    is_remove_ventS: bool = False
    is_remove_ventR: bool = False
    is_mmfs: bool = True
    is_mmfr: bool = True
    type_BH_stator: int = Field(default=0, ge=0, le=2)
    type_BH_rotor: int = Field(default=0, ge=0, le=2)
    is_periodicity_t: bool = False
    is_periodicity_a: bool = False
    angle_stator_shift: float = 0
    angle_rotor_shift: float = 0
    logger_name: str = "Pyleecan.Magnetics"
    Slice_enforced: SliceModel | None = None
    Nslices_enforced: int | None = None
    type_distribution_enforced: str | None = None
    is_current_harm: bool = True
    T_mag: float = 20
    is_periodicity_rotor: bool = False
    is_get_meshsolution: bool = False
    type_torque: Literal["MST", "model"] = "MST"
    loss_dict: dict[LossName, LossModel] = Field(default_factory=dict)

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def solve_slice(self, *args: Any, **kwargs: Any) -> dict: ...

        def build_MS_sliced(self, *args: Any, **kwargs: Any) -> Any: ...

    def comp_axes(self, output: Output) -> dict[str, Data]:
        """Compute the axes required in any Magnetics module.

        Parameters
        ----------
        output : Output
            an Output object (to update)

        Returns
        -------
        axes_dict: {Data}
            Dict containing Time and Angle axes including (anti-)periodicties used in any Magnetics module

        """

        # Get geometry output
        outgeo = output.geo

        # Get axis dict from OutGeo
        axes_dict_geo = outgeo.axes_dict

        # Add periodicities to time and angle axes
        axes_dict = output.simu.input.comp_axes(
            axes_list=["time", "angle"],
            axes_dict_in=axes_dict_geo,
            is_periodicity_a=self.is_periodicity_a,
            is_periodicity_t=self.is_periodicity_t,
            simu=output.simu,
            output=output,
            is_periodicity_rotor=self.is_periodicity_rotor,
        )

        # Check Time periodicities regarding Magnetics model input
        per_t0, is_antiper_t0 = axes_dict["time"].get_periodicity()
        is_periodicity_t0 = per_t0 > 1 or is_antiper_t0
        if not is_periodicity_t0 and self.is_periodicity_t:
            # Remove time periodicity in Magnetic model
            self.is_periodicity_t = False
            per_t_S = outgeo.per_t_S
            if per_t_S is None:
                raise FieldMissingError(
                    "OutGeo.per_t_S is not computed: compute the geometry output first"
                )
            if per_t_S != 1:
                Nt_tot = axes_dict["time"].get_length(is_oneperiod=False)
                if outgeo.is_antiper_t_S:
                    per_t_S *= 2
                get_logger(self).warning(
                    "In Magnetic model, Nt_tot="
                    + str(Nt_tot)
                    + " is not divisible by the machine time periodicity ("
                    + str(per_t_S)
                    + "). Time periodicity removed"
                )

        # Change Time periodicity in case meshsolution is requested
        # and rotor time periodicity is not the same as stator time periodicity
        if self._is_mesh_needed():
            Time = axes_dict["time"]

            # Adjust time periodicity if it is requested but stator and rotor time periodicities don't match
            if self.is_periodicity_t:
                Time_S = Time.model_copy(deep=True)  # Time axis in stator frame
                Time_R = Time.model_copy(deep=True)  # Time axis in rotor frame
                # Get time periodicity in stator and rotor frames
                pert_S, is_apert_S, pert_R, _ = (
                    output.simu.machine.comp_periodicity_time()
                )

                # If there is the same time periodicity for stator and rotor, anti-periodicity in stator frame and anti-periodicity in Time axis
                if pert_S == pert_R and is_apert_S and "antiperiod" in Time.symmetries:
                    # Anti-periodicity in stator frame become periodicity in rotor frame (there is no anti-periodicity in rotor frame)
                    Time_R.symmetries = {"period": Time.symmetries["antiperiod"]}
                else:
                    # Change stator to rotor periodicity
                    Time_R = Time_S.get_axis_periodic(Nper=pert_R, is_aper=False)
                    Time = Time_R.model_copy(deep=True)
                    get_logger(self).debug(
                        f"""In {self.__class__.__name__}, calculating magnetic mesh quantities in stator and rotor frames (is_get_meshsolution=True) :
                setting time periodicity from stator frame (period={pert_S}, is_antiper={str(is_apert_S)}) to rotor frame (period={pert_R}, is_antiper=False)"""
                    )

                # Store time axes for both stator and rotor frame
                axes_dict["time"] = Time
                axes_dict["time_S"] = Time_S
                axes_dict["time_R"] = Time_R

        # Check Angle periodicities regarding Magnetics model input
        per_a0, is_antiper_a0 = axes_dict["angle"].get_periodicity()
        is_periodicity_a0 = per_a0 > 1 or is_antiper_a0
        if not is_periodicity_a0 and self.is_periodicity_a:
            # Remove time periodicity in Magnetic model
            self.is_periodicity_a = False
            per_a = outgeo.per_a
            if per_a is None:
                raise FieldMissingError(
                    "OutGeo.per_a is not computed: compute the geometry output first"
                )
            if per_a != 1:
                Na_tot = axes_dict["angle"].get_length(is_oneperiod=False)
                if outgeo.is_antiper_a:
                    per_a *= 2
                get_logger(self).warning(
                    "In Magnetic model, Na_tot="
                    + str(Na_tot)
                    + " is not divisible by the machine angular periodicity ("
                    + str(per_a)
                    + "). Angular periodicity removed"
                )

        # Compute slice axis
        Slice = self.get_slice_model(simu=output.simu).get_data()

        # Add slice axis
        axes_dict["z"] = Slice

        # Add Time axis on which to calculate torque
        if self._is_mesh_needed() and self.is_periodicity_t:
            # Copy from stator referential Time axis
            Time_Tem = axes_dict["time_S"].model_copy(deep=True)
        else:
            # Copy from standard Time axis
            Time_Tem = axes_dict["time"].model_copy(deep=True)

        # Remove anti-periodicity if any
        if "antiperiod" in Time_Tem.symmetries:
            Time_Tem.symmetries["period"] = Time_Tem.symmetries.pop("antiperiod")

        # Store in axis dict
        axes_dict["time_Tem"] = Time_Tem

        if self.loss_dict:
            # Axes of the losses: the time axis differs (longer period of the stator and rotor frames, without
            # anti-periodicity), the frequency axis of their mean values
            loss_axes, _ = comp_loss_axes(axes_dict)
            axes_dict["time_loss"] = loss_axes["time"]
            axes_dict["freqs_loss"] = loss_axes["freqs"]

        return axes_dict

    def comp_I_mag(
        self, output: Output, Time: Data
    ) -> tuple[np.ndarray | None, np.ndarray | None]:
        """Compute the currents on both stator and rotor laminations for given Magnetics time axis
        Phase currents are divided by the number of parallel circuits per pole and per phase to account
        for actual current in slot conductors.

        Parameters
        ----------
        output: Output
            An Output object
        Time : Data
            Time vector on which to interpolate currents stored in OutElec

        Returns
        -------
        Is_val: ndarray
            Stator current matrix accounting for magnetic periodicities [qs_pera,len(time)]
        Ir_val: ndarray
            Rotor current matrix accounting for magnetic periodicities [qr_pera,len(time)]
        """

        logger = get_logger(self)

        # Extract time vector
        time = Time.get_values(is_smallestperiod=True)

        # Get laminations
        stator = output.simu.machine.stator
        rotor = output.simu.machine.rotor

        # Get stator current from electrical output
        if (
            self.is_mmfs
            and hasattr(stator, "winding")
            and stator.winding is not None
            and stator.winding.conductor is not None
        ):
            # Get Data object on magnetic Time axis
            Is = output.elec.get_Is(Time=Time, output=output)

            # Get the number of parallel circuit per phase of winding
            if hasattr(stator.winding, "Npcp") and stator.winding.Npcp is not None:
                Npcp = stator.winding.Npcp
            else:
                logger.warning("Enforcing Npcp=1 at stator side")
                Npcp = 1

            # Interpolate stator currents on input time vector
            Is_val = np.transpose(
                Is.get_along(
                    "time=axis_data",
                    "phase",
                    axis_data={"time": time},
                    is_squeeze=False,
                )[Is.symbol]
                / Npcp
            )

        else:
            Is_val = None

        # Get rotor current from electrical output
        if (
            self.is_mmfr
            and output.elec.Ir is not None
            and hasattr(rotor, "winding")
            and rotor.winding is not None
            and rotor.winding.conductor is not None
        ):
            # Get Data object
            Ir = output.elec.Ir

            # Get the number of parallel circuit per phase of winding
            if hasattr(rotor.winding, "Npcp") and rotor.winding.Npcp is not None:
                Npcp = rotor.winding.Npcp
            else:
                logger.warning("Enforcing Npcp=1 at rotor side")
                Npcp = 1

            if len(Ir.get_axes("phase")[0].symmetries) > 0 and self.is_periodicity_a:
                str_phase = "phase[oneperiod]"
            else:
                str_phase = "phase"

            # Interpolate stator currents on input time vector
            Ir_val = np.transpose(
                Ir.get_along(
                    "time=axis_data",
                    str_phase,
                    axis_data={"time": time},
                    is_squeeze=False,
                )[Ir.symbol]
                / Npcp
            )

        else:
            Ir_val = None

        return Is_val, Ir_val

    def comp_losses(self, *, output: Output) -> None:
        """Compute the losses of ``loss_dict`` on the magnetic mesh solution (``LossModel.comp_out_loss``), stored in
        ``output.loss.loss_dict``; the mesh solution removed then unless asked (``is_get_meshsolution``).

        The temperatures: of the magnets (``T_mag``) for the rotor, of the windings of the electrical model for the
        stator (20 degrees Celsius without electrical model).

        Parameters
        ----------
        output : Output
            Output of the simulation
        """
        if not self.loss_dict:
            return
        if output.mag.meshsolution is None:
            raise FieldMissingError(
                "OutMag.meshsolution is None: the magnetic losses need the mesh solution (run the magnetic model)"
            )
        elec = output.simu.elec
        Tsta = elec.Tsta if elec is not None else 20
        for name, model in self.loss_dict.items():
            get_logger(self).info(f"Computing the {name} losses")
            output.loss.loss_dict[name] = model.comp_out_loss(
                name, Tsta=Tsta, Trot=self.T_mag, output=output
            )
        axes_mag = output.mag.axes_dict
        if axes_mag is not None:
            # Axes of the losses (OutLoss.get_meshsolution), as LossFEA.comp_axes
            if "time_loss" in axes_mag and "freqs_loss" in axes_mag:
                loss_axes = {
                    "time": axes_mag["time_loss"],
                    "freqs": axes_mag["freqs_loss"],
                }
            else:  # Magnetic axes computed by another model (input flux...)
                loss_axes, _ = comp_loss_axes(axes_mag)
            if "indice_element" in axes_mag:
                loss_axes["indice_element"] = axes_mag["indice_element"]
            output.loss.axes_dict = {
                key: axis.model_copy(deep=True) for key, axis in loss_axes.items()
            }
        if not self.is_get_meshsolution:
            output.mag.meshsolution = None

    def get_loss_models(
        self,
        *,
        machine: Machine,
        type_loss_model_core: str = "Steinmetz",
        is_stacking_factor: bool = True,
    ) -> dict[LossName, LossModel]:
        """Loss models of the magnetic losses of a machine, as the ones of ``LossFEA``, for ``loss_dict``.

        The cores of the stator and rotor, the proximity losses of the stator winding (if any) and the magnets of the
        rotor (if any), with the coefficients fitted on the loss curves of their materials
        (``pyleecan.loss.utils.models.get_loss_models_mag``); the Joule losses are the ones of the electrical model
        (``Electrical.get_loss_models``), the windage losses of the mechanical model (``Mechanics.get_loss_models``).

        Parameters
        ----------
        machine : Machine
            Machine of the simulation (its windings and magnets)
        type_loss_model_core : {"Bertotti", "Steinmetz"}
            Loss model of the cores
        is_stacking_factor : bool
            True to account for the stacking factor of the laminations in the core losses

        Returns
        -------
        loss_dict : dict
            Loss models by name of the losses ("stator core", "stator proximity", "rotor core", "rotor magnets")
        """
        groups = ["stator core", "rotor core"]
        if getattr(machine.stator, "winding", None) is not None:
            groups.append("stator winding")
        has_magnet = getattr(machine.rotor, "has_magnet", None)
        if has_magnet is not None and has_magnet():
            groups.append("rotor magnets")
        models = get_loss_models_mag(
            groups,
            type_loss_model_core=type_loss_model_core,
            is_stacking_factor=is_stacking_factor,
        )
        return cast("dict[LossName, LossModel]", models)

    def get_slice_model(self, *, simu: Simulation) -> SliceModel:
        """Compute the slice axis required in any Magnetics module.

        Parameters
        ----------
        simu : Simulation
            Simulation holding the model

        Returns
        -------
        Slice: DataPattern
            Slice axis

        """

        if self.Slice_enforced is None:
            machine = simu.machine

            # Rotor length
            L = machine.rotor.L1

            # Check rotor skew
            rotor_skew = machine.rotor.skew
            is_rotor_skew = rotor_skew is not None

            # Enforce slice model depending on rotor skew
            slice_model = SliceModel(L=L)

            if rotor_skew is None:
                # Single slice model
                Nslices = 2
                z_list = [-0.5 * L, 0.5 * L]
                is_step = True
                angle_rotor = np.zeros(Nslices)

            else:
                # Slice model is given by skew slices
                if rotor_skew.type_skew == "linear" and not rotor_skew.is_step:
                    if self.Nslices_enforced is None:
                        Nslices = 5
                        get_logger(self).debug(
                            "Enforce Nslices_enforced = " + str(Nslices)
                        )
                    else:
                        Nslices = self.Nslices_enforced
                    if self.type_distribution_enforced is None:
                        type_distribution = "uniform"
                        get_logger(self).debug(
                            "Enforce type_distribution_enforced = " + type_distribution
                        )

                    else:
                        type_distribution = self.type_distribution_enforced

                    # Calculating rotor skew pattern
                    angle_skew, z_skew = rotor_skew.comp_pattern(
                        lam=machine.rotor, machine=machine
                    )
                    # Calculating requested slice distribution
                    slice_model.Nslices = Nslices
                    slice_model.type_distribution = type_distribution
                    z_norm = slice_model.get_distribution()
                    z_list = [z * L for z in z_norm]
                    # Interpolating rotor skew angle given new slice distribution
                    angle_rotor = np.interp(z_list, z_skew, angle_skew)

                else:
                    if self.Nslices_enforced is not None:
                        get_logger(self).info(
                            "Nslice_enforced is defined but rotor is stepped-skew, set mag.slice_model.Nslices = "
                            + str(rotor_skew.Nstep)
                        )
                    angle_rotor, z_list = rotor_skew.comp_pattern(
                        lam=machine.rotor, machine=machine
                    )
                    Nslices = len(z_list)
                is_step = rotor_skew.is_step

            # Store values in slice model
            slice_model.z_list = z_list
            slice_model.Nslices = Nslices
            slice_model.angle_rotor = np.asarray(angle_rotor)
            slice_model.angle_stator = np.zeros(Nslices)
            slice_model.is_step = is_step
            slice_model.is_skew = is_rotor_skew

            self.Slice_enforced = slice_model

        return self.Slice_enforced

    def run(self, *, output: Output) -> None:
        """Run the Magnetics module.

        Parameters
        ----------
        output : Output
            Output of the simulation
        """
        get_logger(self).info("Starting Magnetic module")
        get_logger(self).debug("Using " + self.__class__.__name__ + " object")

        # Get slice model and store it in output
        slice_model = self.get_slice_model(simu=output.simu)
        output.mag.Slice = slice_model

        # Compute and store time and angle axes from elec output
        # and returns additional axes in axes_dict
        axes_dict = self.comp_axes(output)

        # Get z axis
        Slice_axis = cast("DataPattern", axes_dict["z"])
        unique_indices = Slice_axis.unique_indices
        if unique_indices is None:  # No pattern: every slice is solved
            unique_indices = list(range(len(Slice_axis.values)))

        # Get stator and rotor currents if requested
        if "time" in axes_dict:
            Is_val, Ir_val = self.comp_I_mag(output, Time=axes_dict["time"])
        else:
            Is_val, Ir_val = None, None

        # First iteration to check dimensions
        # Assign stator and rotor angle shifts
        angle_stator = slice_model.angle_stator
        angle_rotor = slice_model.angle_rotor
        if angle_stator is None or angle_rotor is None:
            raise FieldMissingError(
                "The slices have no skew angles (SliceModel.angle_stator, angle_rotor)"
            )
        self.angle_stator_shift = float(angle_stator[unique_indices[0]])
        self.angle_rotor_shift = float(angle_rotor[unique_indices[0]])

        # Calculate airgap flux
        Nslices = len(unique_indices)
        if Nslices > 1:
            get_logger(self).info("Solving slice 1 / " + str(Nslices))
        out_dict = self.solve_slice(output, axes_dict, Is_val=Is_val, Ir_val=Ir_val)

        is_loop = True

        if Nslices == 1:
            is_loop = False
            is_resize = True
            for key in ["B_{rad}", "B_{circ}", "B_{ax}", "Tem"]:
                if key in out_dict:
                    if len(out_dict[key].shape) == 3:
                        is_resize = False
                        break
            if is_resize:
                for key in out_dict:
                    if isinstance(out_dict[key], np.ndarray):
                        out_dict[key] = out_dict[key][..., None]
                    elif key == "Phi_wind":
                        for phi_key in out_dict[key]:
                            if len(out_dict[key][phi_key]) != 3:
                                out_dict[key][phi_key] = out_dict[key][phi_key][
                                    ..., None
                                ]
        else:
            for key in ["B_{rad}", "B_{circ}", "B_{ax}", "Tem", "Phi_wind"]:
                if key in out_dict:
                    if key == "Phi_wind":
                        # Take first value in Phi_wind dict
                        val = list(out_dict[key].values())[0]
                    else:
                        val = out_dict[key]
                    if len(val.shape) == 3:
                        if val.shape[2] > 1:
                            # Flux is already 3D -> no loop
                            is_loop = False
            if not is_loop:
                for ii in range(Nslices)[1:]:
                    get_logger(self).info(
                        "Solving slice " + str(ii + 1) + " / " + str(Nslices)
                    )

        if is_loop:
            for key in out_dict:
                if isinstance(out_dict[key], np.ndarray):
                    field = out_dict[key].copy()
                    if np.iscomplexobj(field):
                        dtype = complex
                    else:
                        dtype = float
                    out_dict[key] = np.zeros(
                        tuple([s for s in field.shape] + [Nslices]), dtype=dtype
                    )
                    out_dict[key][..., 0] = field
                elif isinstance(out_dict[key], dict):
                    for key2 in out_dict[key]:
                        if isinstance(out_dict[key][key2], np.ndarray):
                            if np.iscomplexobj(out_dict[key][key2]):
                                dtype = complex
                            else:
                                dtype = float
                            field = out_dict[key][key2].copy()
                            out_dict[key][key2] = np.zeros(
                                tuple([s for s in field.shape] + [Nslices]), dtype=dtype
                            )
                            out_dict[key][key2][..., 0] = field

            # Loop over other slices
            shifts = [
                (float(angle_stator[index]), float(angle_rotor[index]))
                for index in unique_indices[1:]
            ]
            Nt = out_dict["B_{rad}"].shape[0] if "B_{rad}" in out_dict else 1
            out_dict_list = self.solve_slices(
                output, axes_dict, Is_val, Ir_val, shifts=shifts, Nt=Nt
            )
            for ii, out_dict_index in enumerate(out_dict_list):
                # Store in out_dict matrices
                for key in out_dict_index:
                    if isinstance(out_dict_index[key], np.ndarray):
                        out_dict[key][..., ii + 1] = out_dict_index[key]
                    elif isinstance(out_dict[key], dict):
                        for key2 in out_dict[key]:
                            out_dict[key][key2][..., ii + 1] = out_dict_index[key][key2]
                    elif isinstance(out_dict[key], MeshSolution):
                        out_dict[key] = self.build_MS_sliced(
                            out_dict[key],
                            out_dict_index[key],
                            axes_dict,
                            Nslices,
                            ii + 2,
                        )
                    else:
                        # TODO store other outputs in lists
                        out_dict[key] = out_dict_index[key]

        if self._is_mesh_needed() and self.is_periodicity_t and "time_S" in axes_dict:
            # Revert time axis to stator referential
            axes_dict["time"] = axes_dict["time_S"].model_copy(deep=True)

        if self.type_torque == "MST":
            # Torque by the Maxwell stress tensor from the air gap flux density (OutMag.store)
            out_dict.pop("Tem", None)

        # Store magnetic quantities contained in out_dict in OutMag, as Data object if necessary
        output.mag.store(out_dict, axes_dict, output=output)
        output.mag.comp_power(output=output)

        # Calculate magnetic losses
        if self.loss_dict is not None:
            self.comp_losses(output=output)

    def solve_slices(
        self,
        output: Output,
        axes_dict: dict[str, Data],
        Is_val: np.ndarray | None,
        Ir_val: np.ndarray | None,
        *,
        shifts: list[tuple[float, float]],
        Nt: int,
    ) -> list[dict]:
        """Air gap flux of the slices after the first one, one after the other.

        Parameters
        ----------
        output : Output
            Output of the simulation
        axes_dict : dict
            Axes of the simulation
        Is_val : ndarray or None
            Stator currents (qs, Nt) [A]
        Ir_val : ndarray or None
            Rotor currents (qr, Nt) [A]
        shifts : list
            (angle of the stator, angle of the rotor) of each slice [rad]
        Nt : int
            Number of time steps of each slice

        Returns
        -------
        out_dict_list : list
            out_dict of solve_slice for each slice
        """
        out_dict_list = []
        for ii, (angle_stator, angle_rotor) in enumerate(shifts):
            get_logger(self).info(f"Solving slice {ii + 2} / {len(shifts) + 1}")
            self.angle_stator_shift = angle_stator
            self.angle_rotor_shift = angle_rotor
            out_dict_list.append(
                self.solve_slice(output, axes_dict, Is_val=Is_val, Ir_val=Ir_val)
            )
        return out_dict_list

    def _is_mesh_needed(self) -> bool:
        """True if the mesh solution is computed: asked (``is_get_meshsolution``) or needed by the losses."""
        return self.is_get_meshsolution or bool(self.loss_dict)
