from ....classes_common.parents import container_or_parent
import numpy as np

from ....Classes_pydantic.scidatatool.data_1d import Data1D
from ....Classes_pydantic.scidatatool.data_freq import DataFreq
from ....Classes_pydantic.scidatatool.data_time import DataTime
from ....Classes_pydantic.simulation.op_dq import OPdq
from ....Functions_pydantic.SciDataTool.dqh_transformation import dqh2n
from ...simulation.Input import CURRENT_DIR_REF, PHASE_DIR_REF, ROT_DIR_REF
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_mmf_unit(self, Na: int | None = None, Nt: int | None = None, felec: float = 1, current_dir: int | None = None, phase_dir: int | None = None, machine: Machine | None = None) -> tuple[DataTime, DataTime]:
    """Compute the winding unit magnetomotive force for given inputs

    Parameters
    ----------
    self : LamSlotWind
        an LamSlotWind object
    Na : int
        Space discretization for offline computation
    Nt : int
        Time discretization for offline computation
    felec : float
        Stator current frequency to consider
    current_dir: int
        Stator current rotation direction +/-1
    phase_dir: int
        Stator winding phasor rotation direction +/-1
    machine : Machine, optional
        Machine holding the lamination (default: the parent)

    Returns
    -------
    MMF_U : DataTime
        Unit magnetomotive force (Na,Nt)
    WF : DataTime
        Winding functions (qs,Na)

    """
    machine = container_or_parent(self, machine, "machine")

    # Local import: avoids circular imports
    from ....Classes_pydantic.simulation.input_voltage import InputVoltage

    # Check that parent machine is not None
    if machine is None:
        raise Exception("Cannot calculate mmf unit if parent machine is None")
    else:
        pass

    # Compute the winding function and mmf
    if self.winding is None:
        raise Exception("Cannot calculate mmf unit if winding is None")
    else:
        # Get stator winding number of phases
        qs = self.winding.qs

    if current_dir is None:
        current_dir = CURRENT_DIR_REF
    elif current_dir not in [-1, 1]:
        raise Exception("Cannot enforce current_dir other than +1 or -1")

    if phase_dir is None:
        phase_dir = PHASE_DIR_REF
    elif phase_dir not in [-1, 1]:
        raise Exception("Cannot enforce phase_dir other than +1 or -1")

    input = InputVoltage(
        OP=OPdq(felec=felec),
        current_dir=current_dir,
        rot_dir=ROT_DIR_REF,  # rotor rotating dir has not impact on unit mmf
    )
    # Discretization: the Input defaults when not given
    if Na is not None:
        input.Na_tot = Na
    if Nt is not None:
        input.Nt_tot = Nt

    axes_dict = input.comp_axes(
        axes_list=["time", "angle", "phase_S", "phase_R"],
        machine=machine,
        is_periodicity_t=False,
        is_periodicity_a=False,
        is_antiper_t=False,
        is_antiper_a=False,
    )

    # Compute winding function
    angle = axes_dict["angle"].get_values(is_oneperiod=True)
    per_a, _ = axes_dict["angle"].get_periodicity()
    wf = self.comp_wind_function(angle=angle, per_a=per_a)

    # Compute unit current function of time applying constant Id=1 Arms, Iq=Ih=0
    angle_elec = axes_dict["time"].get_values(
        is_oneperiod=True, normalization="angle_elec"
    )

    if qs == 6 and self.winding.dual_tri_phase_shift is not None:
        Is_val = np.zeros((1, 6), dtype=complex)
        Id = 1
        Iq = 0
        I0 = np.sqrt(Id**2 + Iq**2) * np.sqrt(2)
        phi0 = 0
        if not self.winding.is_wye:
            I0 = I0 / np.sqrt(3)
            phi0 = phi0 + np.pi / 6
        Is_val[0, 0] = I0 * np.exp(1j * phi0)
        Is_val[0, 1] = I0 * np.exp(1j * (phi0 + self.winding.dual_tri_phase_shift))
        Is_val[0, 2] = I0 * np.exp(1j * (phi0 + 2 * np.pi / 3))
        Is_val[0, 3] = I0 * np.exp(
            1j * (phi0 + 2 * np.pi / 3 + self.winding.dual_tri_phase_shift)
        )
        Is_val[0, 4] = I0 * np.exp(1j * (phi0 + 4 * np.pi / 3))
        Is_val[0, 5] = I0 * np.exp(
            1j * (phi0 + 4 * np.pi / 3 + self.winding.dual_tri_phase_shift)
        )
        # Create Data object
        Phases = Data1D(
            name="phase",
            unit="",
            values=np.array(["A1", "A2", "B1", "B2", "C1", "C2"]),
            is_components=True,
        )
        Freqs = Data1D(
            values=np.array([felec]),
            unit="Hz",
            name="freqs",
            normalizations=axes_dict["time"].normalizations.copy(),
        )
        Is = DataFreq(
            name="Stator current",
            unit="A",
            symbol="I_s",
            axes=[Freqs, Phases],
            values=Is_val,
        )
        I = Is.get_along(
            "time=axis_data",
            "phase",
            axis_data={"time": axes_dict["time"].get_values(is_oneperiod=True)},
        )["I_s"]
    else:
        Idq = np.zeros((angle_elec.size, 3))
        Idq[:, 0] = np.ones(angle_elec.size)
        I = dqh2n(Idq, angle_elec, n=qs, is_n_rms=False, phase_dir=phase_dir)

    # Compute unit mmf
    mmf_u = np.squeeze(np.dot(I, wf))

    # Create a Data object

    MMF_U = DataTime(
        name="Overall MMF",
        unit="A",
        symbol="MMF",
        axes=[axes_dict["time"], axes_dict["angle"]],
        values=mmf_u,
    )

    WF = DataTime(
        name="Phase MMF",
        unit="A",
        symbol="MMF",
        axes=[axes_dict["angle"], axes_dict["phase_" + self.get_label(machine=machine)]],
        values=wf.T,
    )

    return MMF_U, WF
