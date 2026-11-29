from ....classes_common.errors import FieldMissingError
from ....classes_common.parents import container_or_parent
import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.loss.loss import Loss
    from ....Classes_pydantic.mesh.mesh_solution import MeshSolution
    from ....Classes_pydantic.output.output import Output




def comp_loss(self, meshsol: MeshSolution | None = None, loss: Loss | None = None, output: Output | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Calculate joule losses in stator windings

    Parameters
    ----------
    self: LossModelJoule
        a LossModelJoule object
    meshsol : MeshSolution
        magnetic meshsolution (default: OutMag.meshsolution, only mesh and groups are used)
    loss : Loss, optional
        Loss object holding the model (default: the parent)
    output : Output, optional
        Output of the simulation (default: the parent of the simulation)

    Returns
    -------
    Pjoule_density : ndarray
        Joule loss density function of frequency and elements [W/m3]
    freqs: ndarray
        frequency vector [Hz]
    """
    loss = container_or_parent(self, loss, "loss")
    output = container_or_parent(self, output, "output", depth=3)

    if output is None:
        raise ValueError("Cannot calculate joule losses if simu is not in an Output")

    if output.elec is None:
        raise ValueError("Cannot calculate joule losses if OutElec is None")

    if loss.is_get_meshsolution and output.mag is None:
        raise ValueError("Cannot calculate joule losses if OutMag is None")

    machine = output.simu.machine
    lam = machine.stator if "stator" in self.group else machine.rotor
    T_op = loss.Tsta if "stator" in self.group else loss.Trot

    OP = output.elec.OP
    felec = OP.get_felec()

    Rs = lam.comp_resistance_wind(T=T_op)
    qs = lam.winding.qs

    if self.type_skin_effect > 0:
        # Account for skin effect
        k = self.comp_coeff(
            output=output,
            T_op=T_op,
        )
    else:
        k = 0

    # Calculate overall joule losses
    # #TODO if the model is applied to the rotor of an SCIM, use the rotor current computed from the EEC.
    Id_Iq = OP.get_Id_Iq()
    coeff = qs * Rs * (Id_Iq["Id"] ** 2 + Id_Iq["Iq"] ** 2)
    Pjoule = coeff * (1 + k * felec**2)

    per_a = output.geo.per_a
    if output.geo.is_antiper_a:
        per_a *= 2

    Lst = lam.L1

    # Get surface elements for windings
    ms = meshsol if meshsol is not None else output.mag.meshsolution
    if ms is None:
        raise FieldMissingError("OutMag.meshsolution is None: the magnetic model stored no mesh solution")
    if ms.group is None:
        raise FieldMissingError("MeshSolution.group is None: the mesh solution has no element groups")
    Se = ms.mesh.get_element_area()[ms.group[self.group]]

    # Constant component and twice the electrical frequency have same joule density values
    freqs = np.array([felec])
    Pjoule_density = np.zeros((freqs.size, Se.size))
    Pjoule_density[0, :] = Pjoule / (per_a * Lst * np.sum(Se))

    A = coeff * k
    B = coeff
    self.coeff_dict = {"2": A, "0": B}

    return Pjoule_density, freqs
