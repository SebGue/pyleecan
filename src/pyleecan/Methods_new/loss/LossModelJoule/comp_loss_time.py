from ....classes_common.parents import container_or_parent
import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.scidatatool.data import Data
    from ....Classes_pydantic.loss.loss import Loss
    from ....Classes_pydantic.output.output import Output



def comp_loss_time(self, axes_dict: dict[str, Data], is_mirror: bool, loss: Loss | None = None, output: Output | None = None) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Calculate Joule losses in stator windings over time

    Parameters
    ----------
    self: LossModelJoule
        a LossModelJoule object
    axes_dict: {Data}
            Dict containing Time (including (anti-)periodicties) and Indices axes used in any Loss module
    is_mirror : bool
            True to mirror magnetic mesh quantities calculate in stator and rotor frames to get the same Time axis
    loss : Loss, optional
        Loss object holding the model (default: the parent)
    output : Output, optional
        Output of the simulation (default: the parent of the simulation)

    Returns
    -------
    Pjoule_density : ndarray
        Joule loss density function of time and elements [W/m3]
    Pjoule_dict: {ndarray}
        Dict containing the array of Joule losses over time
    """
    loss = container_or_parent(self, loss, "loss")
    output = container_or_parent(self, output, "output", depth=3)

    if output is None:
        raise ValueError("Cannot calculate Joule losses if simu is not in an Output")

    if output.elec is None:
        raise ValueError("Cannot calculate Joule losses if OutElec is None")

    if loss.is_get_meshsolution and output.mag is None:
        raise ValueError("Cannot calculate Joule losses if OutMag is None")

    # Get magnetic meshsolution and label suffix of the frame in which group quantities are calculated
    meshsol, suffix = output.get_frame_meshsolution(self.group, "Joule losses")

    machine = output.simu.machine
    lam = machine.stator if "stator" in self.group else machine.rotor
    T_op = loss.Tsta if "stator" in self.group else loss.Trot
    Lst = lam.L1
    Rs = lam.comp_resistance_wind(T=T_op)

    if self.type_skin_effect > 0:
        # Account for skin effect
        k = self.comp_coeff(
            output=output,
            T_op=T_op,
        )
    else:
        k = 0

    # Get mesh spatial symmetries (including (anti)-periodicities)
    per_a = meshsol.mesh.sym

    # Get stator currents over time and phases
    Is = output.elec.get_Is(output=output)
    if is_mirror:
        # Rebuild mesh quantities on time steps given by axes_dict
        time_val = axes_dict["time"].get_values(is_smallestperiod=True)
        Is_val = Is.get_along(
            "time=axis_data", "phase[]", axis_data={"time": time_val}
        )[Is.symbol]
    else:
        Is_val = Is.get_along("time[smallestperiod]", "phase[]")[Is.symbol]

    # Calculate Joule losses over time
    Pjoule = Rs * (1 + k) * np.sum(Is_val**2, axis=1)  # Sum over phases

    # Get surface and number of all elements
    Se_all = meshsol.mesh.get_element_area()

    # Get element indices associated to group
    Igrp = meshsol.group[self.group]

    # Get element surface associated to group
    Se = Se_all[Igrp]

    # Calculate uniform element density
    Pjoule_density = Pjoule[:, None] / (per_a * Lst * Se.sum())

    Pjoule_dict = {self.group + " losses": Pjoule}

    OP = output.elec.OP
    felec = OP.get_felec()
    Pjoule_val = Pjoule.mean()
    A = Pjoule_val / (1 + k * felec**2) * k
    B = Pjoule_val / (1 + k * felec**2)

    self.coeff_dict = {"2": A, "0": B}

    return Pjoule_density, Pjoule_dict
