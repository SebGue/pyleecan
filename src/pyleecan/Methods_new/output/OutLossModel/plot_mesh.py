from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.output.out_loss import OutLoss
    from ....Classes_pydantic.output.output import Output


def plot_mesh(
    self,
    group_names: list | None = None,
    save_path: str | None = None,
    out_loss: OutLoss | None = None,
    output: Output | None = None,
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
    out_loss : OutLoss, optional
        OutLoss holding the model (default: the parent)
    output : Output, optional
        Output of the simulation (default: the parent of the OutLoss)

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

    # TODO : do time-dependent version
    # return (
    #     self.get_mesh_solution()
    #     .get_group(group_names)
    #     .plot_contour(
    #         "time[0]",
    #         label=f"{self.name} loss density",
    #         save_path=save_path,
    #     )
    # )
