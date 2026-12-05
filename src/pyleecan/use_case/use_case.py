"""A study defined once, the engine of the use cases."""

from __future__ import annotations

import itertools
from os.path import isfile, splitext
from typing import Any, Callable, Literal

from pydantic import Field

from pyleecan._core.io.load import load, load_machine
from pyleecan._core.logger_context import get_logger
from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.machine.machine import Machine
from pyleecan.output.output import Output
from pyleecan.output.xoutput import XOutput
from pyleecan.simulation.param_explorer_set import ParamExplorerSet
from pyleecan.simulation.simu1 import Simu1
from pyleecan.simulation.var_param_sweep import VarParamSweep
from pyleecan.use_case.reference import Reference
from pyleecan.use_case.use_case_result import UseCaseResult
from pyleecan.use_case.utils.changes import SETTER, apply_changes
from pyleecan.use_case.utils.paths import get_path


class UseCase(PyleecanModel):
    """A study defined once, the engine of the use cases: the simulation of a kind of study, its variants compared,
    the values asked and their references; calling it, ``use_case(fidelity="fast")``, gives a UseCaseResult

    A kind of study is a child class (``UseCaseLUTdq``): its fields are the choices of the study, ``get_simu``
    builds its simulation, ``get_axes`` adds its comparisons, ``convert_output`` and ``get_values`` give its
    results. A use case is an object of such a class.

    The variants are the product of the comparison axes (the machines, the axes of the study, ``axes``), each
    variant a set of changes of the simulation (``apply_changes``); several variants run as a parameter sweep
    (``VarParamSweep``) around the multi-simulation of the study. A field holding another use case (a look-up table
    computed by its use case) is replaced by its output, run at the same fidelity, before the simulation.

    Attributes
    ----------
    name : str
        Name of the use case (and of its simulation)
        Default: ""
    description : str
        What the use case studies
        Default: ""
    machines : list
        Machines (objects, or names of machines of the library: "Toyota_Prius"); several: an axis of comparison
        Default: []
    axes : dict
        Other comparisons: by axis name, the changes of the simulation by variant label
        ({"mesh": {"coarse": {"mag": {"Kmesh_fineness": 0.5}}, "fine": {"mag": {"Kmesh_fineness": 2}}}})
        Default: {}
    simu_changes : dict
        Changes of the simulation of every variant, after the ones of the variant ({"input": {"Nrev": 2}})
        Default: {}
    fast : dict
        Changes of the use case at the fidelity "fast" ({"n_Id": 2, "simu_changes": {"mag": {...}}})
        Default: {}
    results : dict
        Other values asked, by name: their path in the output ("mag.Tem_av", "xoutput_dict.Tem_av.result")
        Default: {}
    references : list
        Expected values of the results, with their tolerance and source
        Default: []
    save_path : str
        File of the output (JSON); at the fidelity "fast", with "_fast" before the extension; "": not saved
        Default: ""
    is_reuse_output : bool
        True to load the output of save_path when the file exists instead of running the simulation
        Default: False
    """

    name: str = ""
    """Name of the use case (and of its simulation)"""
    description: str = ""
    """What the use case studies"""
    machines: list[Machine | str] = Field(default_factory=list)
    """Machines (objects, or names of machines of the library: "Toyota_Prius"); several: an axis of comparison"""
    axes: dict[str, dict[str, dict[str, Any]]] = Field(default_factory=dict)
    """Other comparisons: by axis name, the changes of the simulation by variant label
    ({"mesh": {"coarse": {"mag": {"Kmesh_fineness": 0.5}}, "fine": {"mag": {"Kmesh_fineness": 2}}}})"""
    simu_changes: dict[str, Any] = Field(default_factory=dict)
    """Changes of the simulation of every variant, after the ones of the variant ({"input": {"Nrev": 2}})"""
    fast: dict[str, Any] = Field(default_factory=dict)
    """Changes of the use case at the fidelity "fast" ({"n_Id": 2, "simu_changes": {"mag": {...}}})"""
    results: dict[str, str] = Field(default_factory=dict)
    """Other values asked, by name: their path in the output ("mag.Tem_av", "xoutput_dict.Tem_av.result")"""
    references: list[Reference] = Field(default_factory=list)
    """Expected values of the results, with their tolerance and source"""
    save_path: str = ""
    """File of the output (JSON); at the fidelity "fast", with "_fast" before the extension; "": not saved"""
    is_reuse_output: bool = False
    """True to load the output of save_path when the file exists instead of running the simulation"""

    def __call__(self, fidelity: Literal["full", "fast"] = "full") -> UseCaseResult:
        """Run the use case: a copy at the fidelity, its dependencies, its simulation, its values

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
        if fidelity not in ("full", "fast"):
            raise ValueError(f'fidelity is "full" or "fast", not {fidelity!r}')
        use_case = self.model_copy(deep=True)
        if fidelity == "fast":
            apply_changes(use_case, self.fast)
        # Dependencies: the outputs of the use cases held
        for name in type(use_case).model_fields:
            dependency = getattr(use_case, name)
            if isinstance(dependency, UseCase):
                setattr(use_case, name, dependency(fidelity).output)
        save_path = use_case.get_save_path(fidelity)
        if save_path and use_case.is_reuse_output and isfile(save_path):
            get_logger(self).info(f"{self.name}: output loaded from {save_path}")
            output = load(save_path)
        else:
            output = use_case.run_simu()
            if save_path:
                output.save(save_path)
        return UseCaseResult(
            name=self.name,
            fidelity=fidelity,
            variants=use_case.get_variants(),
            output=output,
            values=use_case.get_values(output=output),
            references=[
                ref for ref in self.references if ref.fidelity in (None, fidelity)
            ],
        )

    def convert_output(self, output: Output) -> Output:
        """Output of a variant as the study gives it (a look-up table...): the output itself for the base class

        Parameters
        ----------
        self : UseCase
            a UseCase object
        output : Output
            Output of the simulation of a variant

        Returns
        -------
        output : Output
            Output of the variant
        """
        return output

    def get_axes(self) -> dict[str, dict[str, dict[str, Any]]]:
        """Comparison axes: the machines (several), then the axes of ``axes``; children add theirs

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        axes : dict
            By axis name, the changes of the simulation by variant label
        """
        axes = {}
        if len(self.machines) > 1:
            axes["machine"] = {
                label: {"machine": machine}
                for label, machine in self.get_machines().items()
            }
        return axes | self.axes

    def get_machines(self) -> dict[str, Machine]:
        """Machines of the use case, by label (their name)

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        machines : dict
            Machine objects (copies, the machines of the library loaded) by label
        """
        if not self.machines:
            raise ValueError(f"{self.name}: no machine, give machines")
        machines = {}
        for index, machine in enumerate(self.machines):
            if isinstance(machine, str):
                label, machine = machine, load_machine(machine)
            else:
                label, machine = (
                    machine.name or f"machine {index}",
                    machine.model_copy(deep=True),
                )
            if label in machines:
                raise ValueError(f"{self.name}: two machines named {label}")
            machines[label] = machine
        return machines

    def get_save_path(self, fidelity: Literal["full", "fast"] = "full") -> str:
        """File of the output at a fidelity

        Parameters
        ----------
        self : UseCase
            a UseCase object
        fidelity : str
            "full" or "fast"

        Returns
        -------
        save_path : str
            ``save_path`` with the extension .json, "_fast" before it at the fidelity "fast"; "" if not saved
        """
        if not self.save_path:
            return ""
        root, extension = splitext(self.save_path)
        if extension.lower() != ".json":
            root, extension = self.save_path, ".json"
        return root + ("_fast" if fidelity == "fast" else "") + extension

    def get_simu(self) -> Simu1:
        """Simulation of the study, with the first machine (the other variants are changes of it); children
        complete it

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        simu : Simu1
            Simulation of the study
        """
        machine = next(iter(self.get_machines().values()))
        return Simu1(name=self.name, machine=machine)

    def get_values(self, *, output: Output) -> dict[str, Any]:
        """Values asked (``results``), read in the output; children add the values of their study

        Parameters
        ----------
        self : UseCase
            a UseCase object
        output : Output
            Output of the use case (an XOutput of the variants when there are several)

        Returns
        -------
        values : dict
            Values by name
        """
        return {name: get_path(output, path) for name, path in self.results.items()}

    def get_variants(self) -> list[str]:
        """Labels of the variants, in the order of their outputs (the labels of the axes joined by ", ")

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        variants : list
            Labels of the variants; [] for a use case without comparison
        """
        axes = self.get_axes()
        if not axes:
            return []
        return [", ".join(labels) for labels in itertools.product(*axes.values())]

    def map_variants(
        self, output: Output, function: Callable[[Output], Any]
    ) -> Any | dict[str, Any]:
        """A value computed on the output of each variant

        Parameters
        ----------
        self : UseCase
            a UseCase object
        output : Output
            Output of the use case
        function : callable
            Value of the output of a variant

        Returns
        -------
        value : Any or dict
            The value, or the values by variant label when there are several variants
        """
        variants = self.get_variants()
        if not variants:
            return function(output)
        assert isinstance(output, XOutput)  # Several variants: a parameter sweep
        return {
            label: function(output.get_output(index))
            for index, label in enumerate(variants)
        }

    def run_simu(self) -> Output:
        """Run the simulation of the study, of each variant when there are several

        Parameters
        ----------
        self : UseCase
            a UseCase object

        Returns
        -------
        output : Output
            Output of the study (``convert_output``); several variants: an XOutput, the output of each variant in
            output_list
        """
        simu = self.get_simu()
        axes = self.get_axes()
        if not axes:
            apply_changes(simu, self.simu_changes)
            return self.convert_output(simu.run())
        # The reference simulation is the first variant: not run twice
        explorers = []
        for index, (axis, variants) in enumerate(axes.items()):
            is_last = index == len(axes) - 1
            values = [
                [changes, self.simu_changes] if is_last else [changes]
                for changes in variants.values()
            ]
            apply_changes(simu, values[0])
            explorers.append(
                ParamExplorerSet(name=axis, symbol=axis, setter=SETTER, value=values)
            )
        simu.var_simu = VarParamSweep(
            name=self.name,
            paramexplorer_list=explorers,
            is_keep_all_output=True,
            # The variants differ: no FEMM file nor look-up table shared
            is_reuse_femm_file=False,
            is_reuse_LUT=False,
            var_simu=simu.var_simu,
        )
        output = simu.run()
        assert isinstance(output, XOutput)  # A multi-simulation
        output.output_list = [
            None if out is None else self.convert_output(out)
            for out in output.output_list
        ]
        if output.xoutput_ref is not None:
            output.xoutput_ref = self.convert_output(output.xoutput_ref)
        return output
