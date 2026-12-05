"""2D plots of the fields (plot_2D_Data)."""

from os.path import join

import pytest
from numpy import linspace, meshgrid, pi, zeros

from pyleecan.scidatatool.data_1d import Data1D
from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime
from pyleecan.scidatatool.norm_affine import NormAffine as Norm_affine


@pytest.mark.parametrize(
    ("axis1", "axis2", "plot_name"),
    [
        ("time", "angle=[0,pi/4,pi/2]", "plot_2D"),
        ("freqs", "angle=[0,pi/4,pi/2]", "plot_2D_freqs"),
        ("wavenumber", "", "plot_2D_wavenumber"),
        ("wavenumber", r"freqs=1{Hz}", "plot_2D_wavenumber_freq"),
    ],
)
def test_plot_2D(axis1, axis2, plot_name, tmp_path):
    """Test plot."""
    Time = DataLinspace(name="time", unit="s", initial=0, final=10, number=1001)
    Angle = DataLinspace(name="angle", unit="rad", initial=0, final=2 * pi, number=2001)
    angle, time = meshgrid(Angle.get_values(), Time.get_values())
    field = time + angle
    Field = DataTime(name="Example field", symbol="Z", axes=[Time, Angle], values=field)

    Field.plot_2D_Data(
        axis1,
        axis2,
        is_show_fig=False,
        save_path=join(tmp_path, f"{plot_name}.png"),
    )
    assert (tmp_path / f"{plot_name}.png").is_file()


def test_normalization(tmp_path):
    Time = DataLinspace(name="time", unit="s", initial=0, final=10, number=1001)
    time = Time.get_values()
    Time.normalizations = {"rpm": Norm_affine(slope=5, offset=2)}
    Angle = DataLinspace(name="angle", unit="rad", initial=0, final=2 * pi, number=2001)
    angle, time = meshgrid(Angle.get_values(), Time.get_values())
    field = time + angle
    Field = DataTime(name="Example field", symbol="Z", axes=[Time, Angle], values=field)

    Field.plot_2D_Data(
        "time->rpm",
        is_show_fig=False,
        save_path=join(tmp_path, "plot_norm.png"),
    )
    assert (tmp_path / "plot_norm.png").is_file()


def test_strings(tmp_path):
    Modes = Data1D(
        name="modes",
        unit="",
        values=["(0,0)", "(1,0)", "(2,0)", "(3,0)", "(4,0)"],
        is_components=True,
        is_overlay=False,
    )
    field = linspace(1, 5, 5)
    Field = DataTime(name="Example field", symbol="Z", axes=[Modes], values=field)

    Field.plot_2D_Data(
        "modes",
        type_plot="bargraph",
        is_show_fig=False,
        save_path=join(tmp_path, "plot_str.png"),
    )

    Freqs = DataLinspace(
        name="freqs",
        unit="Hz",
        initial=0,
        final=1000,
        number=11,
    )
    Modes.is_overlay = True
    field_2d = zeros((11, 5))
    for i in range(11):
        field_2d[i, :] = i * linspace(1, 5, 5)
    Field_2d = DataTime(
        name="Example field", symbol="Z", axes=[Freqs, Modes], values=field_2d
    )

    Field_2d.plot_2D_Data(
        "freqs",
        "modes",
        is_show_fig=False,
        save_path=join(tmp_path, "plot_str_2d.png"),
    )

    Field_2d.plot_3D_Data(
        "freqs",
        "modes",
        is_show_fig=False,
        save_path=join(tmp_path, "plot_str_3d.png"),
    )
    assert (tmp_path / "plot_str.png").is_file()
    assert (tmp_path / "plot_str_2d.png").is_file()
