"""Generic study: a simulation of the objects given, for the studies without a class of their own."""

from __future__ import annotations

from pyleecan.electrical.electrical import Electrical
from pyleecan.force.force import Force
from pyleecan.loss.loss import Loss
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.simulation.input import Input
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_simu import VarSimu
from pyleecan.mechanics.mechanics import Mechanics
from pyleecan.use_case.use_case import UseCase


class UseCaseSimu(UseCase):
    """Generic study: a simulation of the objects given, for the studies without a class of their own.

    Attributes
    ----------
    input : Input or None, default None
        Input of the simulation (InputCurrent...)
    elec : Electrical or None, default None
        Electrical model
    mag : Magnetics or None, default None
        Magnetic model (MagFEMM, MagLUT...)
    force : Force or None, default None
        Force model
    mech : Mechanics or None, default None
        Mechanical model
    loss : Loss or None, default None
        Loss model (LossFEA...)
    var_simu : VarSimu or None, default None
        Multi-simulation of the study (VarLoadCurrent...)
    """

    input: Input | None = None
    """Input of the simulation (InputCurrent...)"""
    elec: Electrical | None = None
    """Electrical model"""
    mag: Magnetics | None = None
    """Magnetic model (MagFEMM, MagLUT...)"""
    force: Force | None = None
    """Force model"""
    mech: Mechanics | None = None
    """Mechanical model"""
    loss: Loss | None = None
    """Loss model (LossFEA...)"""
    var_simu: VarSimu | None = None
    """Multi-simulation of the study (VarLoadCurrent...)"""

    def get_simu(self) -> Simu1:
        """Simulation of the objects given (copies).

        Parameters
        ----------
        self : UseCaseSimu
            a UseCaseSimu object

        Returns
        -------
        simu : Simu1
            Simulation of the study
        """
        simu = super().get_simu()
        for name in ("input", "elec", "mag", "force", "mech", "loss", "var_simu"):
            model = getattr(self, name)
            if model is not None:
                setattr(simu, name, model.model_copy(deep=True))
        return simu
