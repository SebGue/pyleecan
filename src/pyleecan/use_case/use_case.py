from __future__ import annotations

from typing import Any, Literal

from pydantic import Field

from pyleecan._core.io.load import load_machine
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.electrical.electrical import Electrical
from pyleecan.force.force import Force
from pyleecan.loss.loss import Loss
from pyleecan.machine.machine import Machine
from pyleecan.magnetics.magnetics import Magnetics
from pyleecan.output.output import Output
from pyleecan.simulation.input import Input
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_simu import VarSimu
from pyleecan.use_case.reference import Reference
from pyleecan.use_case.use_case_result import UseCaseResult
from pyleecan.use_case.utils.paths import get_path, set_path


class UseCase(PyleecanModel):
    """A study defined once: the simulation built from its objects, run, and the values asked, compared with the
    references; calling it, ``use_case(fidelity="fast")``, gives a UseCaseResult

    The objects given (machine, input, models) replace the ones of ``simu``; ``fast`` gives the settings changed
    for the fast fidelity (non-regression tests: fewer time steps, a coarser mesh). The children of UseCase define
    a kind of study (a look-up table, losses at operating points...) by their fields and by ``run_simu`` and
    ``get_values``.

    Attributes
    ----------
    name : str
        Name of the use case
        Default: ""
    description : str
        What the use case studies
        Default: ""
    machine : Machine or None
        Machine; None: the machine named by machine_name, else the machine of simu
        Default: None
    machine_name : str
        Name of a machine of the library ("Toyota_Prius"), used when machine is None
        Default: ""
    simu : Simu1 or None
        Simulation completed or changed by the other fields; None: a new Simu1
        Default: None
    input : Input or None
        Input of the simulation (InputCurrent...); None: the input of simu
        Default: None
    elec : Electrical or None
        Electrical model; None: the one of simu
        Default: None
    mag : Magnetics or None
        Magnetic model (MagFEMM, MagLUT...); None: the one of simu
        Default: None
    force : Force or None
        Force model; None: the one of simu
        Default: None
    loss : Loss or None
        Loss model (LossFEA...); None: the one of simu
        Default: None
    var_simu : VarSimu or None
        Multi-simulation (VarLoadCurrent...); None: the one of simu
        Default: None
    fast : dict
        Values set at the fidelity "fast", by their path in the use case ("input.Nt_tot", "mag.Kmesh_fineness")
        Default: {}
    results : {str}
        Values asked, by name: their path in the output ("mag.Tem_av", "xoutput_dict.Tem_av.result")
        Default: {}
    references : [Reference]
        Expected values of the results, with their tolerance and source
        Default: []
    """

    name: str = ""
    """Name of the use case"""
    description: str = ""
    """What the use case studies"""
    machine: Machine | None = None
    """Machine; None: the machine named by machine_name, else the machine of simu"""
    machine_name: str = ""
    """Name of a machine of the library ("Toyota_Prius"), used when machine is None"""
    simu: Simu1 | None = None
    """Simulation completed or changed by the other fields; None: a new Simu1"""
    input: Input | None = None
    """Input of the simulation (InputCurrent...); None: the input of simu"""
    elec: Electrical | None = None
    """Electrical model; None: the one of simu"""
    mag: Magnetics | None = None
    """Magnetic model (MagFEMM, MagLUT...); None: the one of simu"""
    force: Force | None = None
    """Force model; None: the one of simu"""
    loss: Loss | None = None
    """Loss model (LossFEA...); None: the one of simu"""
    var_simu: VarSimu | None = None
    """Multi-simulation (VarLoadCurrent...); None: the one of simu"""
    fast: dict[str, Any] = Field(default_factory=dict)
    """Values set at the fidelity "fast", by their path in the use case ("input.Nt_tot", "mag.Kmesh_fineness")"""
    results: dict[str, str] = Field(default_factory=dict)
    """Values asked, by name: their path in the output ("mag.Tem_av", "xoutput_dict.Tem_av.result")"""
    references: list[Reference] = Field(default_factory=list)
    """Expected values of the results, with their tolerance and source"""

    def __call__(self, fidelity: Literal["full", "fast"] = "full") -> UseCaseResult:
        """Run the use case

        Parameters
        ----------
        self : UseCase
            a UseCase object
        fidelity : str
            "full" (the validation: the settings of the use case) or "fast" (the non-regression: with ``fast``)

        Returns
        -------
        result : UseCaseResult
            Output of the simulation, values asked, references of the fidelity
        """
        use_case = self.get_fidelity(fidelity)
        simu = use_case.get_simu()
        output = use_case.run_simu(simu=simu)
        return UseCaseResult(
            name=self.name,
            fidelity=fidelity,
            output=output,
            values=use_case.get_values(output=output),
            references=[
                ref for ref in self.references if ref.fidelity in (None, fidelity)
            ],
        )

    def get_fidelity(self, fidelity: Literal["full", "fast"]) -> UseCase:
        """Copy of the use case at a fidelity: with the values of ``fast`` for "fast"

        Parameters
        ----------
        self : UseCase
            a UseCase object
        fidelity : str
            "full" or "fast"

        Returns
        -------
        use_case : UseCase
            Copy of the use case, the object itself unchanged
        """
        if fidelity not in ("full", "fast"):
            raise ValueError(f'fidelity is "full" or "fast", not {fidelity!r}')
        use_case = self.model_copy(deep=True)
        if fidelity == "fast":
            for path, value in self.fast.items():
                set_path(use_case, path, value)
        return use_case

    def get_simu(self) -> Simu1:
        """Simulation of the use case: a copy of ``simu`` with the objects given

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        simu : Simu1
            Simulation to run
        """
        simu = Simu1() if self.simu is None else self.simu.model_copy(deep=True)
        if not simu.name:
            simu.name = self.name
        if self.machine is not None:
            simu.machine = self.machine.model_copy(deep=True)
        elif self.machine_name:
            simu.machine = load_machine(self.machine_name)
        for name in ("input", "elec", "mag", "force", "loss", "var_simu"):
            model = getattr(self, name)
            if model is not None:
                setattr(simu, name, model.model_copy(deep=True))
        return simu

    def get_values(self, *, output: Output) -> dict[str, Any]:
        """Values asked (``results``), read in the output

        Parameters
        ----------
        self : UseCase
            a UseCase object
        output : Output
            Output of the simulation

        Returns
        -------
        values : dict
            Values by name
        """
        return {name: get_path(output, path) for name, path in self.results.items()}

    def run_simu(self, *, simu: Simu1) -> Output:
        """Run the simulation of the use case

        Parameters
        ----------
        self : UseCase
            a UseCase object
        simu : Simu1
            Simulation (``get_simu``)

        Returns
        -------
        output : Output
            Output of the simulation (XOutput for a multi-simulation)
        """
        return simu.run()
