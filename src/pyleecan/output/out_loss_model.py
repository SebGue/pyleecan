from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np

from pyleecan._core.pyleecan_model import NDArray, PyleecanModel
from pyleecan.mesh.mesh_solution import MeshSolution
from pyleecan.mesh.solution_data import SolutionData
from pyleecan.scidatatool.data_freq import DataFreq
from pyleecan.scidatatool.data_nd import DataND
from pyleecan.scidatatool.data_time import DataTime

if TYPE_CHECKING:
    from pyleecan.output.out_loss import OutLoss
    from pyleecan.output.output import Output


class OutLossModel(PyleecanModel):
    """Gather the loss module outputs

    Attributes
    ----------
    name : str
        Name of the loss
        Default: ""
    loss_density : ndarray or None
        Loss density
        Default: None
    coeff_dict : dict or None
        dict of coefficients to compute the scalar value with respcet to frequency
        Default: None
    group : str
        group to which the loss applies
        Default: ""
    loss_model : str or None
        The name of the loss model used to compute the loss stored in this output
        Default: None
    scalar_value : float or None
        To store the value of get_loss_scalar (for scalar losses or with coeff_dict cleaned)
        Default: None
    loss_data : DataND or None
        DataTime containing losses values over time and for each source of losses : core (hysteresis/eddy/excess) / Joule / proximity / Magnet / Windage
        Default: None
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("group",)
    """Fields whose None (files of v1) is their default"""

    name: str = ""
    """Name of the loss"""
    loss_density: NDArray | None = None
    """Loss density """
    coeff_dict: dict[str, Any] | None = None
    """dict of coefficients to compute the scalar value with respcet to frequency"""
    group: str = ""
    """group to which the loss applies"""
    loss_model: str | None = None
    """The name of the loss model used to compute the loss stored in this output"""
    scalar_value: float | None = None
    """To store the value of get_loss_scalar (for scalar losses or with coeff_dict cleaned)"""
    loss_data: DataND | None = None
    """DataTime containing losses values over time and for each source of losses : core (hysteresis/eddy/excess) / Joule / proximity / Magnet / Windage"""

    def __add__(self, other: OutLossModel | dict | int) -> OutLossModel:
        """Add two loss models output (called for: self + other)

        Parameters
        ----------
        self : OutLossModel
            First loss model to add
        other : OutLossModel or dict or int
            Second loss model to add
            (0: the start value of sum(), self is returned)

        Returns
        -------
        loss_tot : OutLossModel
            Resulting Losses output
        """

        if isinstance(other, int):  # Start value of sum()
            if other == 0:
                return self
            raise TypeError(f"Cannot combine an OutLossModel with {other!r}")
        if isinstance(other, dict):  # Dump of an OutLossModel
            other_loss_density = other["loss_density"]
            other_coeff_dict = other["coeff_dict"] or {}  # None: no coefficients
            other_group = other["group"]
            other_name = other["name"]
        else:
            other_loss_density = other.loss_density
            other_coeff_dict = other.coeff_dict or {}
            other_group = other.group
            other_name = other.name

        if self.loss_density is None or other_loss_density is None:
            raise ValueError(
                f"Cannot combine the losses {self.name!r} and {other_name!r}: a loss density is missing"
            )
        new_loss_density = self.loss_density + other_loss_density
        new_coeff_dict = dict(self.coeff_dict or {})
        for key, value in other_coeff_dict.items():
            if key in new_coeff_dict:
                new_coeff_dict[key] += value
            else:
                new_coeff_dict[key] = value
        new_group = self.group + " + " + other_group
        new_name = self.name + " + " + other_name
        return OutLossModel(
            name=new_name,
            loss_density=new_loss_density,
            coeff_dict=new_coeff_dict,
            group=new_group,
        )

    def __radd__(self, other: OutLossModel | dict | int) -> OutLossModel:
        """Add two loss models output (called for: other + self)

        Parameters
        ----------
        self : OutLossModel
            First loss model to add
        other : OutLossModel or dict or int
            Second loss model to add
            (0: the start value of sum(), self is returned)

        Returns
        -------
        loss_tot : OutLossModel
            Resulting Losses output
        """
        if isinstance(other, int):  # Start value of sum()
            if other == 0:
                return self
            raise TypeError(f"Cannot combine an OutLossModel with {other!r}")
        if isinstance(other, dict):  # Dump of an OutLossModel
            other_loss_density = other["loss_density"]
            other_coeff_dict = other["coeff_dict"] or {}  # None: no coefficients
            other_name = other["name"]
            other_group = other["group"]
        else:
            other_loss_density = other.loss_density
            other_coeff_dict = other.coeff_dict or {}
            other_group = other.group
            other_name = other.name

        if self.loss_density is None or other_loss_density is None:
            raise ValueError(
                f"Cannot combine the losses {self.name!r} and {other_name!r}: a loss density is missing"
            )
        new_loss_density = self.loss_density + other_loss_density
        new_coeff_dict = dict(self.coeff_dict or {})
        for key, value in other_coeff_dict.items():
            if key in new_coeff_dict:
                new_coeff_dict[key] += value
            else:
                new_coeff_dict[key] = value
        new_group = self.group + " + " + other_group
        new_name = self.name + " + " + other_name
        return OutLossModel(
            name=new_name,
            loss_density=new_loss_density,
            coeff_dict=new_coeff_dict,
            group=new_group,
        )

    def __rsub__(self, other: OutLossModel | dict | int) -> OutLossModel:
        """Substract two loss models output (called for: other - self)

        Parameters
        ----------
        self : OutLossModel
            First loss model to sub
        other : OutLossModel or dict or int
            Second loss model to sub
            (0: the start value of sum(), self is returned)

        Returns
        -------
        loss_tot : OutLossModel
            Resulting Losses output
        """

        if isinstance(other, int):  # Start value of sum()
            if other == 0:
                return self
            raise TypeError(f"Cannot combine an OutLossModel with {other!r}")
        if isinstance(other, dict):  # Dump of an OutLossModel
            other_loss_density = other["loss_density"]
            other_coeff_dict = other["coeff_dict"] or {}  # None: no coefficients
            other_group = other["group"]
            other_name = other["name"]
        else:
            other_loss_density = other.loss_density
            other_coeff_dict = other.coeff_dict or {}
            other_group = other.group
            other_name = other.name

        if self.loss_density is None or other_loss_density is None:
            raise ValueError(
                f"Cannot combine the losses {self.name!r} and {other_name!r}: a loss density is missing"
            )
        new_loss_density = other_loss_density - self.loss_density
        new_coeff_dict = other_coeff_dict.copy()
        for key, value in (self.coeff_dict or {}).items():
            if key in new_coeff_dict:
                new_coeff_dict[key] -= value
            else:
                new_coeff_dict[key] = -value
        new_group = self.group + " - " + other_group
        new_name = self.name + " - " + other_name
        return OutLossModel(
            name=new_name,
            loss_density=new_loss_density,
            coeff_dict=new_coeff_dict,
            group=new_group,
        )

    def __sub__(self, other: OutLossModel | dict | int) -> OutLossModel:
        """Substract two loss models output (called for: self - other)

        Parameters
        ----------
        self : OutLossModel
            First loss model to sub
        other : OutLossModel or dict or int
            Second loss model to sub
            (0: the start value of sum(), self is returned)

        Returns
        -------
        loss_tot : OutLossModel
            Resulting Losses output
        """
        if isinstance(other, int):  # Start value of sum()
            if other == 0:
                return self
            raise TypeError(f"Cannot combine an OutLossModel with {other!r}")
        if isinstance(other, dict):  # Dump of an OutLossModel
            other_loss_density = other["loss_density"]
            other_coeff_dict = other["coeff_dict"] or {}  # None: no coefficients
            other_group = other["group"]
            other_name = other["name"]
        else:
            other_loss_density = other.loss_density
            other_coeff_dict = other.coeff_dict or {}
            other_group = other.group
            other_name = other.name

        if self.loss_density is None or other_loss_density is None:
            raise ValueError(
                f"Cannot combine the losses {self.name!r} and {other_name!r}: a loss density is missing"
            )
        new_loss_density = self.loss_density - other_loss_density
        new_coeff_dict = dict(self.coeff_dict or {})
        for key, value in other_coeff_dict.items():
            if key in new_coeff_dict:
                new_coeff_dict[key] -= value
            else:
                new_coeff_dict[key] = -value
        new_group = self.group + " - " + other_group
        new_name = self.name + " - " + other_name
        return OutLossModel(
            name=new_name,
            loss_density=new_loss_density,
            coeff_dict=new_coeff_dict,
            group=new_group,
        )

    def get_loss_scalar(
        self,
        felec: float | None = None,
        out_loss: OutLoss | None = None,
        output: Output | None = None,
    ) -> float | None:
        """Get loss power from coefficients stored in coeff_dict

        Parameters
        ----------
        self : OutLossModel
            an OutLossModel object
        felec : float
            the electrical frequency [Hz]
        out_loss : OutLoss, optional
            OutLoss holding the model
        output : Output, optional
            Output of the simulation

        Returns
        -------
        Ploss : float
            loss power for the specified frequency [W]
        """

        if self.coeff_dict is None:
            return self.scalar_value  # Can be None
        else:
            if felec is None and output is not None and output.elec.OP is not None:
                felec = output.elec.OP.get_felec()
            if felec is None:
                raise ValueError(
                    "OutLossModel.get_loss_scalar needs felec, or the output (output=) with its operating point"
                )
            Ploss = 0
            for key, value in self.coeff_dict.items():
                Ploss += value * felec ** float(key)
            self.scalar_value = Ploss
        return self.scalar_value

    def get_mesh_solution(self, *, out_loss: OutLoss, output: Output) -> MeshSolution:
        """Returns the MeshSolution object corresponding to the losses

        Parameters
        ----------
        self : OutLossModel
            Result of a Loss model computation
        out_loss : OutLoss
            OutLoss holding the model
        output : Output
            Output of the simulation

        Returns
        -------
        MS : MeshSolution
            Losses as fct(freq) on the machine mesh
        """
        # group = meshsol.group
        axes_dict = out_loss.axes_dict
        # freqs = axes_dict["freqs"].get_values()
        # Nelem = meshsol.mesh.element["triangle"].nb_element

        # If = np.argmin(np.abs(freqs[:, None] - self.freqs[None, :]), axis=0)[:, None]
        # Ie = np.array(group[self.group])[None, :]
        # global_loss_density = np.zeros((freqs.size, Nelem))
        # global_loss_density[If, Ie] += self.loss_density

        # TODO : Do time dependent version
        # output = self.parent.parent
        # axes_dict = self.parent.axes_dict

        # Igrp = output.mag.meshsolution.group[self.name]

        # Indice = Data1D(
        #     name="indice",
        #     values=Igrp,
        #     is_components=True,
        #     is_overlay=False,
        # )

        # Loss_density_df = DataTime(
        #     name=f"{self.name} loss density",
        #     unit="W/m3",
        #     symbol="L",
        #     values=self.loss_density,
        #     is_real=True,
        #     axes=[axes_dict["time"], Indice],
        # )

        # Loss_density_sd = SolutionData(
        #     label=Loss_density_df.name,
        #     field=Loss_density_df,
        #     unit=Loss_density_df.unit,
        # )

        # ms_loss = MeshSolution(
        #     label=Loss_density_sd.label,
        #     group=ms_mag.group,
        #     mesh=ms_mag.mesh,
        #     solution_dict={Loss_density_sd.label: Loss_density_sd},
        #     dimension=2,
        # )

        ms_mag = output.mag.get_meshsolution()
        if ms_mag is None or axes_dict is None or self.loss_density is None:
            raise ValueError(
                "The mesh solution of the losses needs the magnetic mesh solution"
                " (is_get_meshsolution=True), the axes of the losses and the loss density"
            )

        # The loss density on all the elements of the mesh (indice_element axis
        # since the OutMag meshsolution of #751; the density of a model is given
        # on the elements of its group), as OutLoss.get_meshsolution
        Indice_Element = axes_dict["indice_element"]
        Nelem = Indice_Element.get_length()
        loss_density = self.loss_density
        if loss_density.shape[-1] != Nelem:
            loss_density_all = np.zeros((loss_density.shape[0], Nelem), dtype=float)
            group = ms_mag.group
            loss_density_all[:, group[self.group]] = loss_density
            loss_density = loss_density_all
        label = f"{self.name} loss density"
        if loss_density.shape[0] == 1:  # Frequency model: average value
            Loss_density_df = DataFreq(
                name=label,
                unit="W/m3",
                symbol="L",
                values=loss_density,
                is_real=True,
                axes=[axes_dict["freqs"], Indice_Element],
            )
        else:  # Time model
            Loss_density_df = DataTime(
                name=label,
                unit="W/m3",
                symbol="L",
                values=loss_density,
                is_real=True,
                axes=[axes_dict["time"], Indice_Element],
            )

        Loss_density_sd = SolutionData(
            label=label,
            field=Loss_density_df,
            unit=Loss_density_df.unit,
        )

        ms_loss = MeshSolution(
            label=label,
            group=ms_mag.group,
            mesh=ms_mag.mesh,
            solution_dict={label: Loss_density_sd},
            dimension=2,
        )

        return ms_loss

    def plot_mesh(
        self,
        group_names: list | None = None,
        save_path: str | None = None,
        *,
        out_loss: OutLoss,
        output: Output,
    ):
        """Plot the losses on the mesh solution

        Parameters
        ----------
        self : OutLossModel
            An OutLossModel object
        group_names : list
            a list of str corresponding to group name(s)
        save_path : str
            path to save the figure
        out_loss : OutLoss
            OutLoss holding the model
        output : Output
            Output of the simulation

        Returns
        -------
        pv_plotter : pyvista.Plotter
            Plotter of the losses
        """
        return (
            self.get_mesh_solution(out_loss=out_loss, output=output)
            .get_group(group_names)
            .plot_contour(
                "freqs=sum",
                label=f"{self.name} loss density",
                save_path=save_path,
            )
        )
