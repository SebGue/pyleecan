"""3D plots of the fields (plot_3D_Data)."""

from os.path import join

import pytest
from numpy import cos, meshgrid, pi, sin

from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime
from pyleecan.scidatatool.norm_affine import NormAffine as Norm_affine


@pytest.mark.parametrize(
    ("axis1", "axis2", "view_2D", "plot_name"),
    [
        ("time", r"angle{°}", True, "plot_3D_flat"),
        ("time", r"angle{°}", False, "plot_3D"),
        ("freqs", "wavenumber", True, "plot_3D_freqs_wavenumber_flat"),
        pytest.param(
            "freqs",
            "wavenumber",
            False,
            "plot_3D_freqs_wavenumber_stem",
            marks=pytest.mark.xfail(
                reason="There is some issue with the axis data configuration in 3D plot "
                "when using fft and is_2D_view=False"
            ),
        ),
    ],
)
def test_plot_3D(axis1, axis2, view_2D, plot_name, tmp_path):
    """Test plot."""
    Time = DataLinspace(name="time", unit="s", initial=0, final=2, number=1001)
    Angle = DataLinspace(name="angle", unit="rad", initial=0, final=2 * pi, number=2001)
    angle, time = meshgrid(Angle.get_values(), Time.get_values())

    # wave parameters
    f = 1
    omega = 2 * pi * f  # angular frequency (rad/s)
    k = 1.0  # angular wavenumber (rad⁻¹)
    phi = 0.0  # phase offset

    field = 3 * sin(omega * time + 1 * angle) + cos(2 * omega * time + 5 * angle)
    Field = DataTime(name="Example field", symbol="Z", axes=[Time, Angle], values=field)

    Field.plot_3D_Data(
        axis1,
        axis2,
        is_2D_view=view_2D,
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

    Field.plot_3D_Data(
        "time->rpm",
        "angle{°}",
        is_2D_view=True,
        is_show_fig=False,
        save_path=join(tmp_path, "plot_norm_3D.png"),
    )
    assert (tmp_path / "plot_norm_3D.png").is_file()
