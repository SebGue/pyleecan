from ....classes_common.parents import container_or_parent
from ....classes_common.errors import FieldMissingError
from ....classes_common.logger_context import get_logger
import os
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data_nd import DataND
    from ....Classes_pydantic.machine.machine import Machine
    from ....Classes_pydantic.simulation.op import OP
    import numpy as np



def comp_fluxlinkage(self, machine: Machine | None = None, OP: OP | None = None, Nt_tot=None) -> tuple[np.ndarray, DataND]:
    """Compute flux linkage using magnetic model in self.fluxlink

    Parameters
    ----------
    self : EEC
        an EEC object
    machine: Machine
        a Machine object
    OP: OP
        an OP object
    Nt_tot:
        Number of time steps for magnetic calculation

    Returns
    ----------
    Phi_dqh_mean: ndarray
        Flux linkage in dqh frame
    Phi_wind: DataND
        Stator flux linkage Data object
    """

    # Local import: avoids circular imports
    from ....Classes_pydantic.simulation.simu1 import Simu1
    from ....Classes_pydantic.simulation.input_current import InputCurrent
    from ....Classes_pydantic.magnetics.mag_femm import MagFEMM


    if self.fluxlink is None:
        mag_model = MagFEMM()
    else:
        mag_model = self.fluxlink.copy()

    get_logger(self).info("Compute flux linkage with FEMM")

    if machine is None:
        machine = self.get_machine_from_parent()

    # Get simulation name and result path (simulation of the machine)
    machine_simu = container_or_parent(machine, None, "simu")
    if isinstance(machine_simu, Simu1) and machine_simu.name not in [None, ""]:
        simu_name = machine_simu.name + "_FluxLinkFEMM"
        path_result = (
            os.path.join(machine_simu.path_result, "FluxLinkFEMM")
            if machine_simu.path_result not in [None, ""]
            else None
        )
    elif machine.name not in [None, ""]:
        simu_name = machine.name + "_FluxLinkFEMM"
        path_result = None
    else:
        simu_name = "FluxLinkFEMM"
        path_result = None

    # Define simulation
    p = machine.get_pole_pair_number()
    simu = Simu1(elec=None, name=simu_name, path_result=path_result, machine=machine)

    simu.input = InputCurrent(OP=OP, Na_tot=200 * p)
    simu.mag = mag_model
    if Nt_tot is not None:
        simu.input.Nt_tot = Nt_tot
    else:
        simu.input.Nt_tot = int(max(simu.mag.nb_worker * 5, 10) * p)

    # Run Simulation
    out = simu.run()

    # Post-Process
    stator_label = machine.stator.get_label(machine=machine)

    if out.mag.Phi_wind is None:
        raise FieldMissingError("OutMag.Phi_wind is None: the simulation stored no winding flux linkage")
    Phi_wind = out.mag.Phi_wind[stator_label]

    Phidqh = Phi_wind.n2dqh(phase_dir=out.elec.phase_dir)
    Phi_dqh_mean = Phidqh.get_along("time=mean", "phase")[Phidqh.symbol]

    return Phi_dqh_mean, Phi_wind
