from ....classes_common.parents import container_or_parent
import numpy as np

from ....Functions_pydantic.SciDataTool.derivation_integration import integrate
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.output.output import Output


def comp_torque_MT(self, output: Output | None = None) -> np.ndarray | None:
    """Compute the rotor electromagnetic torque from Maxwell Stress Tensor.

    Parameters
    ----------
    self : OutMag
        an OutMag object
    output : Output, optional
        Output of the simulation holding the object (default: the parent)

    Returns
    -------
    Tem_slice : ndarray or None
        Rotor electromagnetic torque per slice [N] (None without radial and
        tangential flux density)

    """
    output = container_or_parent(self, output, "output")
    Tem_slice = None
    B = self.B

    if (
        B is not None
        and "radial" in B.components.keys()
        and "tangential" in B.components.keys()
    ):
        machine = output.simu.machine

        # Load airgap Maxwell Stress Tensor
        Brphiz = B.get_rphiz_along(
            "time[smallestperiod]",
            "angle[smallestperiod]",
            "z[smallestpattern]",
            is_squeeze=False,
        )

        Br = Brphiz["radial"]
        Bt = Brphiz["tangential"]

        if self.Rag is None:
            R = machine.comp_Rgap_mec()
        else:
            R = self.Rag

        # Magnetic void permeability
        mu_0 = 4 * np.pi * 1e-7

        # Integrate over angle to get the electromagnetic torque per slice
        Nper, _ = B.get_axes()[1].get_periodicity()
        Tem_slice = (
            R**2
            / mu_0
            * integrate(
                values=Br * Bt,
                ax_val=Brphiz["angle"],
                index=1,
                Nper=Nper,
                is_aper=False,
                is_phys=True,
            )[:, 0, :]
        )

        if Tem_slice.ndim == 1:
            Tem_slice = Tem_slice[:, None]

    return Tem_slice
