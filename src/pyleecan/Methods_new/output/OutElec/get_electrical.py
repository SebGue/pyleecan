from ....classes_common.parents import container_or_parent
import numpy as np


from ....Classes_pydantic.scidatatool.data_1d import Data1D
from ....Classes_pydantic.scidatatool.data_freq import DataFreq
from ....Classes_pydantic.scidatatool.data_time import DataTime
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data import Data
    from ....Classes_pydantic.scidatatool.data_nd import DataND
    from ....Classes_pydantic.output.output import Output


def get_electrical(
    self,
    data_dict: dict,
    Time: Data | None = None,
    is_dqh: bool = False,
    is_fund_only: bool = False,
    is_harm_only: bool = False,
    is_freq: bool | None = None, output: Output | None = None,
) -> DataND:
    """Generic getter to return voltage/current as DataND object

    Parameters
    ----------
    self : OutElec
        an OutElec object
    data_dict: dict
        Requested quantity (name, unit, symbol 'U_s' / 'I_s', lam_label, Ad, Aq)
    Time : Data
        Time axis
    is_dqh : bool
        True to rotate in DQH frame
    is_fund_only : bool
        True to return only fundamental component
    is_harm_only : bool
        True to return only components at higher frequencies than fundamental component
    is_freq: bool
        True to calculate dqh transformation in frequency domain
    output : Output, optional
        Output of the simulation holding the object (default: the parent)

    Returns
    -------
    obj: DataND
        Requested quantity
    """
    output = container_or_parent(self, output, "output")

    if is_fund_only and is_harm_only:
        raise Exception("is_fund_only and is_harm_only cannot be both True")

    # Get object from OutElec
    quantity = data_dict["symbol"].replace("_", "")
    obj = getattr(self, quantity)

    # Get requested quantity in data_dict
    if obj is None:
        if Time is None:
            Time = self.axes_dict["time"]

        lamination = output.simu.machine.get_lam_by_label(data_dict["lam_label"])

        # Recalculate quantity
        qs = lamination.winding.qs
        phase_label = "phase_" + data_dict["lam_label"]
        Phase = self.axes_dict[phase_label].copy()

        if is_freq:
            N = 1
            Freqs = Data1D(
                name="freqs",
                symbol="",
                unit="Hz",
                normalizations=Time.normalizations.copy(),
                is_components=Time.is_components,
                values=np.array([0]),
            )
            axes_list = [Freqs, Phase]
            DataClass = DataFreq
        else:
            N = Time.get_length(is_smallestperiod=True)
            Time_bis = Time.copy()
            is_aper = False
            if "antiperiod" in Time_bis.symmetries:
                is_aper = True
                Time_bis.symmetries["period"] = Time_bis.symmetries.pop("antiperiod")
            axes_list = [Time_bis, Phase]
            DataClass = DataTime

        # Generate quantity according to Ad/Aq, Ah=0
        if (
            data_dict["Ad"] is not None
            and data_dict["Aq"] is not None
            and (data_dict["Ad"] != 0 or data_dict["Aq"] != 0)
        ):
            # Generate constant dqh values along time
            A_val = np.zeros((N, 3))
            A_val[:, 0] = data_dict["Ad"]
            A_val[:, 1] = data_dict["Aq"]
        else:
            # Enforce zero values in quantity
            A_val = np.zeros((N, qs))

        if qs != 3 and A_val.shape[1] != qs:
            # Case where qs>3, Phase axis contains qs labels but A_val matrix 2nd dimension relates to DQH (size 3 and not qs)
            Phase_dqh = self.axes_dict[phase_label].copy()
            Phase_dqh.values = np.array(["D", "Q", "H"])
            axes_list[1] = Phase_dqh

        A_dqh = DataClass(
            name=data_dict["name"],
            unit=data_dict["unit"],
            symbol=data_dict["symbol"],
            axes=axes_list,
            values=A_val,
        )

        # Check requested referential
        if is_dqh:
            obj = A_dqh
        elif is_freq:
            obj = A_dqh.dqh2n(
                n=qs,
                current_dir=self.current_dir,
                felec=self.OP.felec,
                is_n_rms=False,
                phase_dir=self.phase_dir,
            )
        else:
            obj = A_dqh.dqh2n(n=qs, is_n_rms=False, phase_dir=self.phase_dir)
            if is_aper:
                obj.axes[0].symmetries["antiperiod"] = obj.axes[0].symmetries.pop(
                    "period"
                )

    else:
        if Time is not None:
            # Interpolate values on Time vector
            obj = obj.get_data_along(
                "time=axis_data", "phase", axis_data={"time": Time.get_values()}
            )

        if is_dqh:
            # Convert to DQH frame
            if is_freq:
                # The frequency transformation whatever the class of the field
                # (a DataDual has its own n2dqh, on its time data): as the
                # legacy n2dqh_DataFreq function
                obj = DataFreq.n2dqh(
                    obj,
                    is_dqh_rms=True,
                    phase_dir=self.phase_dir,
                    current_dir=self.current_dir,
                    felec=self.OP.get_felec(),
                )
            else:
                obj = obj.n2dqh(is_dqh_rms=True, phase_dir=self.phase_dir)

    if is_fund_only or is_harm_only:
        if Time is None and not is_dqh:
            # Copy object to leave original object unchanged
            obj = obj.copy()

        # Fundamental is at felec in ABC frame, 0Hz in dqh frame
        felec = (1 - int(is_dqh)) * self.OP.get_felec()
        # Get data object with quantity harmonics higher than fundamental component
        obj = obj.get_data_along("freqs", "phase")
        # Get index of fundamental frequency
        Freqs = obj.axes[0]
        freqs = Freqs.get_values()
        ifund = np.argmin(np.abs(freqs - felec))

        if is_fund_only:
            # Keep only fundamental frequency
            Freqs_fund = Data1D(
                name=Freqs.name,
                symbol=Freqs.symbol,
                unit=Freqs.unit,
                normalizations=Freqs.normalizations,
                is_components=Freqs.is_components,
                values=np.array([freqs[ifund]]),
            )
            obj.axes[0] = Freqs_fund
            obj.values = obj.values[ifund, ...]

        elif is_harm_only:
            # Find all indices
            iharm = [ii for ii in range(freqs.size) if ii != ifund]
            # Remove fundamental frequency component
            Freqs_harm = Data1D(
                name=Freqs.name,
                symbol=Freqs.symbol,
                unit=Freqs.unit,
                normalizations=Freqs.normalizations,
                is_components=Freqs.is_components,
                values=freqs[iharm],
            )
            obj.axes[0] = Freqs_harm
            obj.values = obj.values[iharm, ...]

    return obj
