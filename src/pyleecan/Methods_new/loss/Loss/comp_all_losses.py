from ....classes_common.parents import container_or_parent
from ....classes_common.errors import FieldMissingError
import numpy as np

from ....Classes_pydantic.output.out_loss_model import OutLossModel
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.mesh.mesh_solution import MeshSolution
    from ....Classes_pydantic.output.output import Output


def comp_all_losses(
    self,
    axes_dict: dict | None = None,
    meshsol: MeshSolution | None = None, output: Output | None = None,
) -> None:
    """Compute all the losses models set in model_dict

    Parameters
    ----------
    self : Loss
        A Loss object
    axes_dict : dict
        Dict containing axes for loss calculation
    meshsol : MeshSolution
        magnetic meshsolution with stator and rotor solutions merged (default: OutMag.get_meshsolution())
    output : Output, optional
        Output of the simulation (default: the parent of the simulation)
    """
    output = container_or_parent(self, output, "output", depth=2)

    out_loss = output.loss
    # Store dict of axes
    if axes_dict is not None:
        out_loss.axes_dict = axes_dict
    else:  # The axes stored before (Loss.run)
        axes_dict = out_loss.axes_dict
        if axes_dict is None:
            raise FieldMissingError("OutLoss.axes_dict is None: the loss axes are not computed")

    if meshsol is None:
        meshsol = output.mag.get_meshsolution()
        if meshsol is None:
            raise FieldMissingError("OutMag.meshsolution is None: the magnetic simulation stored no mesh solution")
    group = meshsol.group
    if group is None:
        raise FieldMissingError("MeshSolution.group is None: the mesh solution has no element groups")
    freqs = axes_dict["freqs"].get_values()
    Nelem = meshsol.mesh.element_dict["triangle"].nb_element

    out_loss.loss_dict = dict()
    for key, model in self.model_dict.items():
        # Compute losses for each model
        P_density, f_array = model.comp_loss(meshsol=meshsol, loss=self, output=output)
        if self.is_get_meshsolution:
            loss_density = np.zeros((freqs.size, Nelem))
            If = np.argmin(np.abs(freqs[:, None] - f_array[None, :]), axis=0)[:, None]
            Ie = np.array(group[model.group])[None, :]
            loss_density[If, Ie] += P_density
        else:
            loss_density = None
        # Store results of each model in a different object
        out_loss_model = OutLossModel(
            name=key,
            loss_density=loss_density,
            scalar_value=None,
            coeff_dict=model.coeff_dict,
            group=model.group,
            loss_model=type(model).__name__,
        )
        out_loss.loss_dict[key] = out_loss_model
