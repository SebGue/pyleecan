from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.errors import FieldMissingError, InputError
from pyleecan._core.logger_context import get_logger
from pyleecan.loss.loss import Loss
from pyleecan.loss.utils.axes import comp_loss_axes
from pyleecan.loss.utils.models import (
    get_loss_models_elec,
    get_loss_models_mag,
    get_loss_models_mech,
)
from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.output.output import Output
    from pyleecan.scidatatool.data import Data


class LossFEA(Loss):
    """Simplified loss module, with predefined loss models for a quick setup.

    Attributes
    ----------
    k_ed_enforced : float or None, default None
        User-defined eddy-current loss coefficient to enforce in Bertotti and Steinmetz iron loss model [W/(m3*T2*Hz2)]
    k_hy_enforced : float or None, default None
        User-defined hysteresis loss coefficient to enforce in Bertotti and Steinmetz iron loss model [W/(m3*T2*Hz)]
    k_p_enforced : float or None, default None
        User-defined proximity loss coefficient to enforce in proximity loss model [W/(m3*T2*Hz2)]
    type_skin_effect : int, default 1
        Skin effect for resistance calculation (0 to ignore skin effect, 1 to consider it)
    type_loss_model_core : str, default "Steinmetz"
        Loss model for iron cores : "Bertotti" or "Steinmetz"
    is_stacking_factor : bool, default True
        True to consider lamination stacking factor when calculating core losses
    k_ex_enforced : float or None, default None
        User-defined hysteresis loss coefficient to enforce in Bertotti iron loss model [W/(m3*T2*Hz2)]
    alpha_B_enforced : float or None, default None
        User-defined hysteresis loss exponent for flux density to enforce for in Bertotti and Steinmetz model
    is_calc_windage_loss : bool, default False
        True to calculate windage losses in the airgap
    alpha_f_enforced : float or None, default None
        User-defined hysteresis loss exponent for frequency to enforce for in Steinmetz model
    is_dynamic : bool, default False
        False to calculate average losses in frequency domain, True to calculate dynamic losses over time (not validated yet)
    """

    k_ed_enforced: float | None = None
    k_hy_enforced: float | None = None
    k_p_enforced: float | None = None
    type_skin_effect: int = 1
    type_loss_model_core: str = "Steinmetz"
    is_stacking_factor: bool = True
    k_ex_enforced: float | None = None
    alpha_B_enforced: float | None = None
    is_calc_windage_loss: bool = False
    alpha_f_enforced: float | None = None
    is_dynamic: bool = False

    def comp_axes(  # ty: ignore[invalid-method-override]
        self, output: Output
    ) -> tuple[dict[str, Data], bool]:
        """Compute the axes required in Loss module.

        Parameters
        ----------
        output : Output
            an Output object (to update)

        Returns
        -------
        axes_dict: {Data}
            Dict containing Time (including (anti-)periodicties) and Indices axes used in any Loss module
        is_mirror : bool
            True to mirror magnetic mesh quantities calculate in stator and rotor frames to get the same Time axis
        """

        axes_dict_mag = output.mag.axes_dict
        if axes_dict_mag is None:
            raise FieldMissingError(
                "OutMag.axes_dict is None: the magnetic axes are not computed"
            )
        # Time and frequency axes, as the losses of the magnetic model (Magnetics.comp_axes)
        axes_dict, is_mirror = comp_loss_axes(axes_dict_mag)
        # Element indices axis for mesh calculation and plotting
        axes_dict["indice_element"] = axes_dict_mag["indice_element"].model_copy(
            deep=True
        )
        return axes_dict, is_mirror

    def run(self, *, output: Output) -> None:
        """Run the LossFEA module.

        Parameters
        ----------
        output : Output
            Output of the simulation
        """

        OP = output.elec.OP
        if OP is None:
            raise FieldMissingError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        get_logger(self).info("Starting Loss module")
        get_logger(self).info("Computing losses with LossFEA model")

        # get output

        # Get fundamental frequency
        felec = OP.get_felec()

        if output.mag.meshsolution is None:
            raise InputError(
                "The LossFEA object must use a magnetic meshsolution calculated by a magnetics FEA model to run"
            )

        if self.type_loss_model_core not in ["Bertotti", "Steinmetz"]:
            raise InputError(
                "The LossFEA object only accepts ['Bertotti','Steinmetz'] as self.type_loss_model_core"
            )

        axes_dict, is_mirror = self.comp_axes(output)

        # Define all relevant loss models
        # The models of the electrical, magnetic and mechanical models, in the order of the names of the overall
        # losses ("stator core + stator joule + ..."); the windage losses named "airgap windage"
        groups = list(output.mag.meshsolution.group)
        models = get_loss_models_elec(groups, type_skin_effect=self.type_skin_effect)
        models |= get_loss_models_mag(
            groups,
            type_loss_model_core=self.type_loss_model_core,
            is_stacking_factor=self.is_stacking_factor,
            k_hy=self.k_hy_enforced,
            k_ed=self.k_ed_enforced,
            k_ex=self.k_ex_enforced,
            alpha_B=self.alpha_B_enforced,
            alpha_f=self.alpha_f_enforced,
            k_p=self.k_p_enforced,
        )
        if self.is_calc_windage_loss:
            for model in get_loss_models_mech(groups).values():
                models["airgap windage"] = model
        order = [
            "stator core",
            "stator joule",
            "stator proximity",
            "rotor core",
            "rotor magnets",
            "airgap windage",
        ]
        self.model_dict = {name: models[name] for name in order if name in models}

        loss_dict = {}
        group_all, name_all = "", ""
        for group_name, model in self.model_dict.items():
            if self.is_dynamic:
                loss_density, loss_val_dict = model.comp_loss_time(
                    axes_dict,
                    is_mirror=is_mirror,
                    Tsta=self.Tsta,
                    Trot=self.Trot,
                    output=output,
                )
            else:
                loss_density, loss_val_dict, freqs = model.comp_loss_freq(
                    Tsta=self.Tsta, Trot=self.Trot, output=output
                )

            loss_mean = 0
            list_loss_val = []
            for key, val in loss_val_dict.items():
                if "losses" in key:
                    # Ignore dict entries without losses in it since they are contributions to the loss type (e.g. hysteresis/eddy-current/excess for Bertotti iron losses)
                    if self.is_dynamic:
                        # Average over time step
                        loss_mean = val.mean()
                    else:
                        # Sum over frequency
                        loss_mean = val.sum()
                list_loss_val.append(val[:, None])

            Ax_losses = Data1D(
                name="type",
                unit=" ",
                values=np.array(list(loss_val_dict.keys())),
                is_components=True,
                is_overlay=True,
                filter={"type": []},
            )

            if self.is_dynamic:
                loss_data = DataTime(
                    name=group_name,
                    symbol="L",
                    unit="W",
                    values=np.hstack(list_loss_val),
                    axes=[axes_dict["time"].model_copy(deep=True), Ax_losses],
                )

            else:
                Freqs = Data1D(
                    name="freqs",
                    unit="Hz",
                    values=freqs,
                    normalizations=dict(axes_dict["time"].normalizations or {}),
                )
                loss_data = DataFreq(
                    name=group_name,
                    symbol="L",
                    unit="W",
                    values=np.hstack(list_loss_val),
                    axes=[Freqs, Ax_losses],
                )
            if not model.coeff_dict:
                raise FieldMissingError(
                    f"The loss model {group_name!r} computed no coefficients (coeff_dict)"
                )
            # Store results of each model in a different object
            loss_dict[group_name] = OutLossModel(
                name=group_name,
                loss_density=loss_density,
                scalar_value=loss_mean,
                group=model.group,
                loss_model=type(model).__name__,
                loss_data=loss_data,
                coeff_dict=model.coeff_dict.copy(),
            )

            if not self.is_dynamic:
                # Check consistency of scalar_value and coeff_dict
                scalar = loss_dict[group_name].get_loss_scalar(felec)
                assert scalar is not None  # Given by coeff_dict
                diff = loss_mean - scalar
                np.testing.assert_almost_equal(diff, 0)

            # Concatenate model group and name for the overall OutLossModel
            group_all += model.group + " + "
            name_all += group_name + " + "

        # Storing axes_dict in OutLoss (requested for OutLoss.get_meshsolution)
        output.loss.axes_dict = axes_dict

        # Storing loss_dict in OutLoss (requested for OutLoss.get_meshsolution)
        output.loss.loss_dict = loss_dict
        loss_dict = output.loss.loss_dict  # The stored dict

        # Calculate meshsolution to get overall loss density
        loss_density_all = output.loss.get_meshsolution(output=output)["L"].field.values

        # Add overall OutLossModel by adding all losses sources
        coeff_dict_all = {}
        for group_name, model in loss_dict.items():
            if not model.coeff_dict:
                raise FieldMissingError(
                    f"OutLossModel.coeff_dict is empty: the loss model {group_name!r} has no coefficients"
                )
            for key, value in model.coeff_dict.items():
                if key in coeff_dict_all:
                    coeff_dict_all[key] += value
                else:
                    coeff_dict_all[key] = value

        output.loss.loss_dict["overall"] = OutLossModel(
            name=name_all[:-3],  # Remove last " + "
            loss_density=loss_density_all,
            coeff_dict=coeff_dict_all,
            group=group_all[:-3],  # Remove last " + "
        )

        # Store input power
        Pem_av, P_joule = output.mag.Pem_av, loss_dict["stator joule"].scalar_value
        if Pem_av is None or P_joule is None:
            raise FieldMissingError(
                "The input power needs OutMag.Pem_av (magnetic model) and the Joule losses of"
                " the stator"
            )
        output.loss.P_in = Pem_av + P_joule

        # Store output power
        loss_overall = loss_dict["overall"].get_loss_scalar(felec, output=output)
        assert loss_overall is not None  # Given by coeff_dict_all
        output.loss.P_out = output.loss.P_in - loss_overall

        # Store efficiency
        output.loss.efficiency = output.loss.P_out / output.loss.P_in

        # Store mechanical torque
        output.loss.Tmech_av = output.loss.P_out / (2 * np.pi * OP.get_N0() / 60)

        if not self.is_get_meshsolution:
            # Remove meshsolution in OutLoss if loss meshsolution not requested
            output.loss.meshsolution = None

        if (
            self.is_clean_magmesh
            and output.simu.mag is not None
            and not output.simu.mag.is_get_meshsolution
        ):
            # Remove magnetic meshsolution in OutMag if clean is requested
            output.mag.meshsolution = None
