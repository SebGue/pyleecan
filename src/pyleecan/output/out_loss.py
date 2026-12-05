"""Gather the loss module outputs."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, cast

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import PyleecanModel
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.solution_data import SolutionData
from pyleecan.output.out_loss_model import OutLossModel
from pyleecan.scidatatool.data import Data
from pyleecan.scidatatool.plot.plot_2d import plot_2D

if TYPE_CHECKING:
    from pyleecan.output.output import Output


class OutLoss(PyleecanModel):
    """Gather the loss module outputs

    Attributes
    ----------
    axes_dict : {Data} or None
        Dict containing axes data used for Magnetics
        Default: None
    loss_dict : {OutLossModel}
        Dict containing OutLossModel objects for each type of loss
        Default: {}
    logger_name : str
        Name of the logger to use
        Default: "Pyleecan.Loss"
    meshsolution : MeshSolution or None
        FEA software mesh and solution
        Default: None
    P_in : float or None
        Input electric power used to calculate efficiency
        Unit: W; Default: None
    P_out : float or None
        Output mechanical power used to calculate efficiency
        Unit: W; Default: None
    efficiency : float or None
        Efficiency (p.u)
        Default: None
    Tmech_av : float or None
        Average mechanical torque
        Unit: Nm; Default: None
    """

    axes_dict: dict[str, Data] | None = None
    """Dict containing axes data used for Magnetics"""
    loss_dict: dict[str, OutLossModel] = Field(default_factory=dict)
    """Dict containing OutLossModel objects for each type of loss"""
    logger_name: str = "Pyleecan.Loss"
    """Name of the logger to use"""
    meshsolution: MeshSolution | None = None
    """FEA software mesh and solution"""
    P_in: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Input electric power used to calculate efficiency"""
    P_out: float | None = Field(default=None, json_schema_extra={"unit": "W"})
    """Output mechanical power used to calculate efficiency"""
    efficiency: float | None = None
    """Efficiency (p.u)"""
    Tmech_av: float | None = Field(default=None, json_schema_extra={"unit": "Nm"})
    """Average mechanical torque"""

    def __getitem__(self, idx):
        """Method to behave like a dict and iterate in the object"""
        return self.loss_dict.__getitem__(idx)

    def __len__(self) -> int:
        """Method to behave like a dict and iterate in the object"""
        return len(self.loss_dict)

    def comp_power(self, *, output: Output) -> None:
        """Overall losses ("overall": the sum of the coefficients of the losses) and power balance: input power
        (electromagnetic power and Joule losses), output power, efficiency, mechanical torque; done by the
        simulation when its models computed losses (their ``loss_dict``) without loss model (``simu.loss``)

        Parameters
        ----------
        self : OutLoss
            an OutLoss object
        output : Output
            Output of the simulation holding the object
        """
        OP = output.elec.OP
        if OP is None:
            raise ValueError(
                "OutElec.OP is not set: generate the input first (gen_input)"
            )
        Pem_av = output.mag.Pem_av
        if Pem_av is None:
            raise ValueError(
                "The power balance needs the electromagnetic power (OutMag.Pem_av): run a magnetic model"
            )
        felec = OP.get_felec()
        losses = {
            name: loss for name, loss in self.loss_dict.items() if name != "overall"
        }
        coeff_dict: dict[str, float] = {}
        for name, loss in losses.items():
            if loss.coeff_dict is None:
                raise ValueError(
                    f"The losses {name!r} have no coefficients (OutLossModel.coeff_dict)"
                )
            for key, value in loss.coeff_dict.items():
                coeff_dict[key] = coeff_dict.get(key, 0) + value
        overall = OutLossModel(
            name=" + ".join(losses),
            coeff_dict=coeff_dict,
            group=" + ".join(loss.group for loss in losses.values()),
        )
        self.loss_dict["overall"] = overall
        P_joule = 0.0
        for name in JOULE_LOSSES:
            if name in losses:
                value = losses[name].get_loss_scalar(felec)
                assert value is not None  # Given by coeff_dict
                P_joule += value
        loss_overall = overall.get_loss_scalar(felec)
        assert loss_overall is not None  # Given by coeff_dict
        self.P_in = Pem_av + P_joule
        self.P_out = self.P_in - loss_overall
        self.efficiency = self.P_out / self.P_in
        self.Tmech_av = self.P_out / (2 * np.pi * OP.get_N0() / 60)

    def get_loss_density_ag(self, *, output: Output) -> float:
        """Get loss density in the airgap

        Parameters
        ----------
        self : OutLoss
            an OutLoss object
        output : Output
            Output of the simulation holding the object

        Returns
        -------
        loss_density_ag : float
            airgap loss density [W/m^2]

        """

        loss = self.get_loss_overall()

        machine = output.simu.machine

        Rag = machine.comp_Rgap_mec()
        Sag = 2 * np.pi * Rag * machine.stator.L1

        loss_density_ag = loss / Sag

        return loss_density_ag

    def get_loss_overall(self) -> float:
        """Get overall loss by summing all losses in OutLoss

        Parameters
        ----------
        self : OutLoss
            an OutLoss object

        Returns
        -------
        loss : float
            overall loss [W]

        """

        overall_loss = 0

        for loss in self.loss_dict.values():
            if loss.scalar_value is not None:
                overall_loss += loss.scalar_value

        return overall_loss

    def get_meshsolution(self, output: Output | None = None) -> MeshSolution:
        """Get loss density meshsolution

        Parameters
        ----------
        self : OutLoss
            an OutLoss object
        output : Output, optional
            Output of the simulation holding the object

        Returns
        -------
        ms_loss : MeshSolution
            Losses as function of time on the machine mesh

        """

        if self.meshsolution is None:
            axes_dict = self.axes_dict
            if output is None or output.mag.meshsolution is None or axes_dict is None:
                raise ValueError(
                    "The loss mesh solution needs the output (output=) with the magnetic mesh"
                    " solution (is_get_meshsolution=True), and the axes of the losses"
                )
            # Get mesh and groups from magnetic meshsolution
            meshsol = output.mag.meshsolution
            mesh = meshsol.mesh
            group = meshsol.group

            # Get axes
            densities = [loss.loss_density for loss in self.loss_dict.values()]
            if not densities or any(density is None for density in densities):
                raise ValueError(
                    "Every loss model needs its loss density (loss_density)"
                )
            Ndim1 = cast(np.ndarray, densities[0]).shape[0]
            Indice_Element = axes_dict["indice_element"]
            Nelem = Indice_Element.get_length()
            if Ndim1 == 1:
                axis_list = [
                    axes_dict["freqs"].model_copy(deep=True),
                    Indice_Element.model_copy(deep=True),
                ]
            else:
                axis_list = [
                    axes_dict["time"].model_copy(deep=True),
                    Indice_Element.model_copy(deep=True),
                ]

            # Get loss density values stored in OutLossModelTime objects
            loss_density = np.zeros((Ndim1, Nelem), dtype=float)
            for outloss in self.loss_dict.values():
                Igrp = group[outloss.group]
                loss_density[:, Igrp] += outloss.loss_density

            # Build SolutionData (labelled by its symbol)
            label = "L"
            solution_data = SolutionData.build_solution_data(
                field=loss_density,
                axis_list=axis_list,
                name="Loss density",
                symbol=label,
                unit="W/m3",
                type_element="triangle",
            )

            # Build meshsolution
            self.meshsolution = MeshSolution(
                solution_dict={label: solution_data},
                label=label,
                mesh=mesh,
                group=group,
                dimension=2,
            )

        return self.meshsolution

    def get_power_dict(self, *, output: Output) -> dict[str, float | None]:
        """Return a dictionnary with all the scalar losses

        Parameters
        ----------
        self : OutLoss
            An OutLoss object
        output : Output
            Output of the simulation holding the object

        Returns
        -------
        power_dict : {float}
            Dictionnary of all the scalar losses
        """

        out = output
        if out.elec is None or out.elec.OP is None:
            raise Exception("Error: OP is not set")

        power_dict = dict(
            [
                (o.name, o.get_loss_scalar(out.elec.OP.felec))
                for o in self.loss_dict.values()
            ]
        )

        if out.mag is not None and out.mag.Pem_av is not None:
            power_dict["total_power"] = out.mag.Pem_av

        return power_dict

    def plot_losses(
        self,
        N0_array: np.ndarray | None = None,
        save_path: str | None = None,
        is_show_fig: bool = True,
        *,
        output: Output,
    ) -> None:
        """Plot the losses as a fct of speed

        Parameters
        ----------
        self : OutLoss
            An OutLoss object
        N0_array : ndarray
            speed array to use as X axis [rpm]
        save_path : str
            full path including folder, name and extension of the file to save if save_path is not None
        is_show_fig : bool
            True to show figure after plot
        output : Output
            Output of the simulation holding the object
        """

        if N0_array is None:
            N0_array = np.linspace(10, 8000, 100)

        p = output.simu.machine.get_pole_pair_number()

        array_list = [
            np.array(
                [
                    out_loss.get_loss_scalar(speed / 60 * p, output=output)
                    for speed in N0_array
                ]
            )
            for out_loss in self.loss_dict.values()
        ]

        plot_2D(
            [N0_array],
            array_list,
            xlabel="Speed [rpm]",
            ylabel="Losses [W]",
            legend_list=[out_loss.name for out_loss in self.loss_dict.values()],
            is_show_fig=is_show_fig,
            save_path=save_path,
        )


LossName = Literal[
    "stator joule",
    "rotor joule",
    "stator proximity",
    "stator core",
    "rotor core",
    "rotor magnets",
    "windage",
    "bearings",
]
"""Names of the losses computed by the models of the simulation (``loss_dict`` of the electrical, magnetic and
mechanical models), the keys of ``OutLoss.loss_dict``"""

JOULE_LOSSES: tuple[LossName, ...] = ("stator joule", "rotor joule")
"""Losses in the windings, from the currents: the input power is the electromagnetic power plus them"""
