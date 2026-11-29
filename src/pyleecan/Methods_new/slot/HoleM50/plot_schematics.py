from ....classes_common.parents import container_or_parent
import matplotlib.pyplot as plt
import numpy as np

from ....Classes_pydantic.geometry.arc1 import Arc1
from ....Classes_pydantic.machine.lam_hole import LamHole
from ....Classes_pydantic.geometry.segment import Segment
from ....definitions import config_dict
from ....Functions_pydantic.Plot import ARROW_COLOR, ARROW_WIDTH, MAIN_LINE_COLOR, MAIN_LINE_STYLE, MAIN_LINE_WIDTH, P_FONT_SIZE, SC_FONT_SIZE, SC_LINE_COLOR, SC_LINE_STYLE, SC_LINE_WIDTH, TEXT_BOX, plot_quote
from ....classes_common.errors import ParentMissingError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from typing import Any
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from ....Classes_pydantic.machine.lamination import Lamination

MAGNET_COLOR = config_dict["PLOT"]["COLOR_DICT"]["MAGNET_COLOR"]


def plot_schematics(
    self,
    is_default: bool = False,
    is_return_default: bool = False,
    is_add_point_label: bool = False,
    is_add_schematics: bool = True,
    is_add_main_line: bool = True,
    type_add_active=True,
    save_path: str | None = None,
    is_show_fig: bool = True,
    fig: Figure | None = None,
    ax: Axes | None = None,
    lam: Lamination | None = None,
) -> tuple[Figure, Axes] | Lamination:
    """Plot the schematics of the slot

    Parameters
    ----------
    self : HoleM50
        A HoleM50 object
    is_default : bool
        True: plot default schematics, else use current slot values
    is_return_default : bool
        True: return the default lamination used for the schematics (skip plot)
    is_add_point_label : bool
        True to display the name of the points (Z1, Z2....)
    is_add_schematics : bool
        True to display the schematics information (W0, H0...)
    is_add_main_line : bool
        True to display "main lines" (slot opening and 0x axis)
    type_add_active : int
        0: No active surface, 1: active surface as winding, 2: active surface as magnet
    save_path : str
        full path including folder, name and extension of the file to save if save_path is not None
    is_show_fig : bool
        To call show at the end of the method
    fig : Matplotlib.figure.Figure
        existing figure to use if None create a new one
    ax : Matplotlib.axes.Axes object
        Axis on which to plot the data
    lam : Lamination
        Lamination of the hole (default: the parent of the hole)

    Returns
    -------
    fig : Matplotlib.figure.Figure
        Figure containing the schematics
    ax : Matplotlib.axes.Axes object
        Axis containing the schematics
    -------
    lam : LamHole
        Default lamination used for the schematics
    """
    lam = container_or_parent(self, lam, "lam")

    # Use some default parameter
    if is_default:
        hole = type(self)(
            H0=0.01496,
            H1=0.0065,
            H2=0.003,
            H3=0.0085,
            H4=0.004,
            W0=0.042,
            W1=0.005,
            W2=0.004,
            W3=0.007,
            W4=0.0129,
            Zh=8,
        )
        lam = LamHole(
            Rint=0.05532, Rext=0.0812, is_internal=True, is_stator=False, hole=[hole]
        )
        if is_return_default:
            return lam
        else:
            return hole.plot_schematics(
                is_default=False,
                is_return_default=False,
                is_add_point_label=is_add_point_label,
                is_add_schematics=is_add_schematics,
                is_add_main_line=is_add_main_line,
                type_add_active=type_add_active,
                save_path=save_path,
                is_show_fig=is_show_fig,
                fig=fig,
                ax=ax,
                lam=lam,
            )
    elif type_add_active == 0:
        # Remove magnets
        lam = lam.copy()
        lam.hole[0].remove_magnet()
        return lam.hole[0].plot_schematics(
            is_default=False,
            is_add_point_label=is_add_point_label,
            is_add_schematics=is_add_schematics,
            is_add_main_line=is_add_main_line,
            type_add_active=2,
            save_path=save_path,
            is_show_fig=is_show_fig,
            fig=fig,
            ax=ax,
            lam=lam,
        )
    else:
        # Getting the main plot
        if lam is None:
            raise ParentMissingError("Error: The hole is not inside a Lamination")
        alpha = np.pi / 2  # To rotate the schematics
        rot = np.exp(1j * alpha)
        fig, ax = lam.plot(
            alpha=np.pi / self.Zh + alpha,
            is_show_fig=False,
            is_lam_only=type_add_active == 0,
            fig=fig,
            ax=ax,
        )  # center hole on Ox axis
        sp = 2 * np.pi / self.Zh
        Rbo = self.get_Rbo(lam=lam)
        point_dict = self._comp_point_coordinate(lam=lam)

        # Adding point label
        if is_add_point_label:
            for name, Z in point_dict.items():
                Z = Z * rot
                ax.text(Z.real, Z.imag, name, fontsize=P_FONT_SIZE, bbox=TEXT_BOX)

        # Adding schematics
        if is_add_schematics:
            kwargs: dict[str, Any] = dict(
                fig=fig,
                ax=ax,
                color=ARROW_COLOR,
                linewidth=ARROW_WIDTH,
                is_arrow=True,
                fontsize=SC_FONT_SIZE,
            )
            # W0
            line = Segment(begin=point_dict["Z9"] * rot, end=point_dict["Z9s"] * rot)
            line.plot(
                label="W0", offset_label=self.W0 * 0.3 + 1j * self.H3 * 0.2, **kwargs
            )
            # W1
            line = Segment(
                begin=(point_dict["Z8"] + point_dict["Z7"]) / 2 * rot,
                end=(point_dict["Z8s"] + point_dict["Z7s"]) / 2 * rot,
            )
            line.plot(label="W1", offset_label=-1j * self.H3 * 0.4, **kwargs)
            # W2
            line = Segment(begin=point_dict["Z8"] * rot, end=point_dict["Z8b"] * rot)
            line.plot(label="W2", offset_label=1j * self.H3 * 0.2, **kwargs)
            # W3
            line = Segment(
                begin=(point_dict["Z1s"] + point_dict["Z11s"]) * 0.5 * rot,
                end=(point_dict["Z1"] + point_dict["Z11"]) * 0.5 * rot * np.exp(1j * sp),
            )
            line.plot(label="W3", offset_label=-1j * self.H3 * 0.3, **kwargs)
            # W4
            line = Segment(begin=point_dict["Z5"] * rot, end=point_dict["Z4"] * rot)
            line.plot(label="W4", offset_label=-1j * self.H3 * 0.3, **kwargs)
            # H0
            line = Segment(begin=Rbo * rot, end=point_dict["Z8"].real * rot)
            line.plot(
                label="H0", offset_label=self.W0 * 0.05 + 1j * self.H3 * 0.2, **kwargs
            )
            # H1
            line = Segment(
                begin=Rbo * np.exp(-1j * sp / 2) * rot,
                end=(Rbo - self.H1) * np.exp(-1j * sp / 2) * rot,
            )
            line.plot(label="H1", offset_label=self.H3 * 0.2, **kwargs)
            # H2
            line = Segment(
                begin=(point_dict["Z3s"] + point_dict["Z6s"]) * 0.5 * rot,
                end=(point_dict["Z4s"] + point_dict["Z5s"]) * 0.5 * rot,
            )
            line.plot(label="H2", offset_label=self.H3 * 0.2, **kwargs)
            # H3
            line = Segment(begin=point_dict["Z4s"] * rot, end=point_dict["Z8cs"] * rot)
            line.plot(label="H3", offset_label=self.H3 * 0.2, **kwargs)
            # H4
            line = Segment(begin=point_dict["Z9s"] * rot, end=point_dict["Z10s"] * rot)
            line.plot(label="H4", offset_label=self.H3 * 0.2, **kwargs)

        if is_add_main_line:
            lines = []
            # Ox axis
            lines.append(Segment(begin=0, end=lam.Rext * 1.5 * rot))

            # Tooth axis
            lines.append(Segment(begin=0, end=lam.Rext * 1.5 * np.exp(1j * sp / 2) * rot))

            lines.append(Segment(begin=0, end=lam.Rext * 1.5 * np.exp(-1j * sp / 2) * rot))
            # H1 radius
            R = Rbo - self.H1
            rot_N = np.exp(-1j * np.pi / 2 * 0.9) * rot
            rot_P = np.exp(1j * np.pi / 2 * 0.9) * rot
            lines.append(
                Arc1(begin=R * rot_N, end=R * rot_P, radius=R, is_trigo_direction=True)
            )
            # H4 radius
            R = Rbo - self.H1 + self.H4
            lines.append(
                Arc1(begin=R * rot_N, end=R * rot_P, radius=R, is_trigo_direction=True)
            )
            # W1 lines
            lines.append(Segment(begin=point_dict["Z7"] * rot, end=point_dict["Z7s"] * rot))
            lines.append(Segment(begin=point_dict["Z8"] * rot, end=point_dict["Z8s"] * rot))
            # W2 lines
            lines.append(Segment(begin=point_dict["Z8"] * rot, end=point_dict["Z8a"] * rot))
            lines.append(Segment(begin=point_dict["Z8s"] * rot, end=point_dict["Z8as"] * rot))
            # H2 lines
            lines.append(Segment(begin=point_dict["Z3s"] * rot, end=point_dict["Z6s"] * rot))

            for line in lines:
                line.plot(
                    fig=fig,
                    ax=ax,
                    color=MAIN_LINE_COLOR,
                    linestyle=MAIN_LINE_STYLE,
                    linewidth=MAIN_LINE_WIDTH,
                )

        # Zooming and cleaning
        W = abs(point_dict["Z11s"].imag) * 1.3
        Rint = lam.Rint
        Rext = lam.Rext

        ax.axis("equal")
        ax.set_ylim(Rint, Rext)
        ax.set_xlim(-W, W)
        manager = plt.get_current_fig_manager()
        if manager is not None:
            manager.set_window_title(type(self).__name__ + " Schematics")
        ax.set_title("")
        ax.get_legend().remove()
        ax.set_axis_off()
        fig.tight_layout()

        # Save / Show
        if save_path is not None:
            fig.savefig(save_path)
            plt.close(fig=fig)

        if is_show_fig:
            fig.show()
        return fig, ax
