"""Abstract Loss Model Class."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from pyleecan._core.errors import FieldMissingError
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_freq import DataFreq

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class LossModel(PyleecanModel):
    """Abstract Loss Model Class

    Attributes
    ----------
    name : str
        Name of the loss simulation (has to be unique)
        Default: ""
    group : str
        Group in which the loss will be computed
        Default: ""
    coeff_dict : dict or None
        dict of coefficients to compute losses with respect to frequency
        Default: None
    """

    name: str = ""
    """Name of the loss simulation (has to be unique)"""
    group: str = ""
    """Group in which the loss will be computed"""
    coeff_dict: dict[str, Any] | None = None
    """dict of coefficients to compute losses with respect to frequency"""

    if TYPE_CHECKING:
        # Members of the daughter classes, for the type checkers
        # (not defined at runtime: no field, no method)

        def comp_loss(self, *args: Any, **kwargs: Any) -> Any: ...

        def comp_loss_time(self, *args: Any, **kwargs: Any) -> Any: ...

        def comp_loss_freq(self, *args: Any, **kwargs: Any) -> Any: ...

    def comp_out_loss(
        self, name: str, *, Tsta: float, Trot: float, output: Output
    ) -> OutLossModel:
        """Losses of the model in the frequency domain (``comp_loss_freq``), stored as in ``LossFEA``

        Parameters
        ----------
        self : LossModel
            a LossModel object
        name : str
            Name of the losses ("stator core"...)
        Tsta : float
            Temperature of the stator [deg Celsius]
        Trot : float
            Temperature of the rotor [deg Celsius]
        output : Output
            Output of the simulation

        Returns
        -------
        out_loss_model : OutLossModel
            Losses: density on the elements of the group, contributions by frequency (``loss_data``), total
            (``scalar_value``), coefficients of the polynomial in the electrical frequency (``coeff_dict``)
        """
        loss_density, loss_val_dict, freqs = self.comp_loss_freq(
            Tsta=Tsta, Trot=Trot, output=output
        )
        if self.coeff_dict is None:
            raise FieldMissingError(
                f"The loss model {name!r} computed no coefficients (coeff_dict)"
            )
        scalar_value = 0.0
        for key, values in loss_val_dict.items():
            if (
                "losses" in key
            ):  # The other keys: contributions (hysteresis, eddy currents...)
                scalar_value = float(values.sum())
        Time = output.mag.axes_dict["time"] if output.mag.axes_dict else None
        loss_data = DataFreq(
            name=name,
            symbol="L",
            unit="W",
            values=np.hstack([values[:, None] for values in loss_val_dict.values()]),
            axes=[
                Data1D(
                    name="freqs",
                    unit="Hz",
                    values=freqs,
                    normalizations=dict(Time.normalizations) if Time else {},
                ),
                Data1D(
                    name="type",
                    unit=" ",
                    values=np.array(list(loss_val_dict.keys())),
                    is_components=True,
                    is_overlay=True,
                    filter={"type": []},
                ),
            ],
        )
        return OutLossModel(
            name=name,
            loss_density=loss_density,
            scalar_value=scalar_value,
            group=self.group,
            loss_model=type(self).__name__,
            loss_data=loss_data,
            coeff_dict=self.coeff_dict.copy(),
        )
