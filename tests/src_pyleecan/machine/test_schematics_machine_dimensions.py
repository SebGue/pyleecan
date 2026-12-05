from os.path import join

import matplotlib.pyplot as plt
from numpy import exp, pi

from pyleecan.geometry.segment import Segment
from pyleecan.machine.frame import Frame
from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.machine.lamination import Lamination
from pyleecan.machine.machine_ud import MachineUD
from pyleecan.machine.shaft import Shaft
from pyleecan.machine.utils.schematics import ARROW_WIDTH, SC_FONT_SIZE
from pyleecan.scidatatool.plot.figure import init_fig

ARROW_COLOR = "r"


class Test_plot_dimensions(object):
    def test_Shaft_Rotor_Stator(self, tmp_path):
        """Slot Schematics."""
        file_name = "Dimension_Shaft_Rotor_Stator.png"
        file_path = join(tmp_path, file_name)
        # Machine definition
        frame = Frame(Rint=0.8, Rext=1)
        stator = Lamination(
            Rint=0.6, Rext=frame.Rint, is_stator=True, is_internal=False
        )
        airgap = 0.1
        rotor = Lamination(
            Rint=0.2, Rext=stator.Rint - airgap, is_stator=False, is_internal=True
        )
        lam_list = [rotor, stator]
        shaft = Shaft(Drsh=rotor.Rint * 2)
        test_obj = MachineUD(frame=frame, lam_list=lam_list, shaft=shaft)
        # Plot
        (fig, ax, _, _) = init_fig(shape="default")
        test_obj.plot(
            fig=fig,
            ax=ax,
            is_show_fig=False,
            save_path=None,
        )
        # Figure clean up
        W = frame.Rext * 1.1
        fig = plt.gcf()
        ax = plt.gca()
        plt.gca().set_aspect("equal", adjustable="box")
        ax.set_xlim(-W / 10, W)
        ax.set_ylim(-W / 10, W)
        ax.set_title("")
        ax.set_axis_off()
        # Add Schematics
        line = Segment(begin=0, end=rotor.Rint * exp(1j * pi / 4 * 3))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Rotor.Rint",
            offset_label=(-1.7 + 1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=rotor.Rext * exp(1j * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Rotor.Rext",
            offset_label=(1 - 0.1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=stator.Rint * exp(1j * 2 * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Stator.Rint",
            offset_label=(1 + 1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=stator.Rext * exp(1j * pi / 2))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Stator.Rext",
            offset_label=(0.5 + 2j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=rotor.Rext, end=stator.Rint)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Airgap",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=frame.Rext, end=frame.Rint)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Wfra",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=rotor.Rint, end=-rotor.Rint)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Drsh",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        # Save Results
        fig.savefig(file_path)
        plt.close()

    def test_Rotor_Stator(self, tmp_path):
        """Slot Schematics."""
        file_name = "Dimension_Rotor_Stator.png"
        file_path = join(tmp_path, file_name)
        # Machine definition
        frame = Frame(Rint=0.8, Rext=1)
        stator = Lamination(
            Rint=0.6, Rext=frame.Rint, is_stator=True, is_internal=False
        )
        airgap = 0.1
        rotor = Lamination(
            Rint=0, Rext=stator.Rint - airgap, is_stator=False, is_internal=True
        )
        lam_list = [rotor, stator]
        test_obj = MachineUD(frame=frame, lam_list=lam_list)
        # Plot
        (fig, ax, _, _) = init_fig(shape="default")
        test_obj.plot(
            fig=fig,
            ax=ax,
            is_show_fig=False,
            save_path=None,
        )
        # Figure clean up
        W = frame.Rext * 1.1
        fig = plt.gcf()
        ax = plt.gca()
        plt.gca().set_aspect("equal", adjustable="box")
        ax.set_xlim(-W / 10, W)
        ax.set_ylim(-W / 10, W)
        ax.set_title("")
        ax.set_axis_off()
        # Add Schematics
        line = Segment(begin=0, end=rotor.Rext * exp(1j * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Rotor.Rext",
            offset_label=(1 - 0.1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=stator.Rint * exp(1j * 2 * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Stator.Rint",
            offset_label=(1 + 1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=stator.Rext * exp(1j * pi / 2))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Stator.Rext",
            offset_label=(0.5 + 2j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=rotor.Rext, end=stator.Rint)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Airgap",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=frame.Rext, end=frame.Rint)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Wfra",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        # Save Results
        fig.savefig(file_path)
        plt.close()

    def test_Stator_Rotor(self, tmp_path):
        """Slot Schematics."""
        file_name = "Dimension_Stator_Rotor.png"
        file_path = join(tmp_path, file_name)
        # Machine definition
        rotor = Lamination(Rint=0.6, Rext=1, is_stator=False, is_internal=False)
        airgap = 0.1
        stator = Lamination(
            Rint=0, Rext=rotor.Rint - airgap, is_stator=True, is_internal=True
        )
        lam_list = [rotor, stator]
        test_obj = MachineUD(lam_list=lam_list)
        # Plot
        (fig, ax, _, _) = init_fig(shape="default")
        test_obj.plot(
            fig=fig,
            ax=ax,
            is_show_fig=False,
            save_path=None,
        )
        # Figure clean up
        W = rotor.Rext * 1.1
        fig = plt.gcf()
        ax = plt.gca()
        plt.gca().set_aspect("equal", adjustable="box")
        ax.set_xlim(-W / 10, W)
        ax.set_ylim(-W / 10, W)
        ax.set_title("")
        ax.set_axis_off()
        # Add Schematics
        line = Segment(begin=0, end=rotor.Rext * exp(1j * pi / 2))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Rotor.Rext",
            offset_label=(0.5 + 2j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=rotor.Rint * exp(1j * 2 * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Rotor.Rint",
            offset_label=(1 + 1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=0, end=stator.Rext * exp(1j * pi / 6))
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Stator.Rext",
            offset_label=(1 - 0.1j) * W / 10,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        line = Segment(begin=rotor.Rint, end=stator.Rext)
        line.plot(
            fig=fig,
            ax=ax,
            color=ARROW_COLOR,
            linewidth=ARROW_WIDTH,
            label="Airgap",
            offset_label=-1j * W / 15,
            is_arrow=True,
            fontsize=SC_FONT_SIZE,
        )
        # Save Results
        fig.savefig(file_path)
        plt.close()

    def test_plot_SCR_schematics(self, tmp_path):
        """Generate the schematics for Short Circuit Ring."""
        file_name = "ShortCircuitRing_schematics.png"
        file_path = join(tmp_path, file_name)
        # Plot schematics
        test_obj = LamSquirrelCage()
        test_obj.plot_schematics_scr(
            is_default=True, is_show_fig=False, save_path=file_path
        )
