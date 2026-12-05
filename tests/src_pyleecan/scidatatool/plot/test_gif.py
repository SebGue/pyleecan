"""Animations (gif) of the fields."""

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from pyleecan.scidatatool.data_linspace import DataLinspace
from pyleecan.scidatatool.data_time import DataTime
from pyleecan.scidatatool.vector_field import VectorField


def make_field(is_3d: bool = False) -> DataTime:
    """Rotating wave over time, angle (and z)."""
    axes = [
        DataLinspace(
            name="time",
            unit="s",
            initial=0,
            final=1,
            number=20,
            include_endpoint=False,
        ),
        DataLinspace(
            name="angle",
            unit="rad",
            initial=0,
            final=2 * np.pi,
            number=30,
            include_endpoint=False,
        ),
    ]
    time, angle = (axis.get_values() for axis in axes)
    values = np.cos(2 * np.pi * time[:, None] - 2 * angle[None, :])
    if is_3d:
        axes.append(DataLinspace(name="z", unit="m", initial=0, final=1, number=4))
        values = values[:, :, None] * np.arange(1, 5)
    return DataTime(name="Flux", symbol="B", unit="T", axes=axes, values=values)


def check_gif(path, nb_frames: int):
    with Image.open(path) as image:
        assert image.n_frames == nb_frames
        first = np.asarray(image.convert("RGB"))
        image.seek(1)
        assert not np.array_equal(first, np.asarray(image.convert("RGB")))


def test_animation_2d(tmp_path):
    make_field().plot_2D_Data_Animated(
        "time[oneperiod]{s}",
        "Title",
        "angle",
        nb_frames=3,
        unit="SI",
        y_min=None,
        y_max=None,
        save_path=str(tmp_path / "gif.png"),
    )
    check_gif(tmp_path / "gif.gif", 3)


def test_animation_3d(tmp_path):
    make_field(is_3d=True).plot_3D_Data_Animated(
        "z[oneperiod]{m}",
        "Title",
        "time",
        "angle",
        nb_frames=3,
        save_path=str(tmp_path / "gif.png"),
    )
    check_gif(tmp_path / "gif.gif", 3)


def test_animation_vector_field(tmp_path):
    """One gif per component: the first axis was taken for the title."""
    field = make_field()
    vector = VectorField(
        name="Flux", symbol="B", components={"radial": field, "tangential": field}
    )
    vector.plot_2D_Data_Animated(
        "time[oneperiod]{s}",
        "angle",
        nb_frames=3,
        component_list=["radial"],
        save_path=str(tmp_path / "gif.png"),
    )
    check_gif(tmp_path / "gif.gif", 3)


def test_animation_quiver(tmp_path):
    field = make_field()
    vector = VectorField(
        name="Flux", symbol="B", components={"radial": field, "tangential": field}
    )
    fig, ax = plt.subplots()
    vector.plot_2D_Data_Animated(
        "time",
        "angle",
        nb_frames=3,
        type_plot="quiver",
        radius=1.0,
        fig=fig,
        ax=ax,
        is_plot_only=True,
        save_path=str(tmp_path / "gif.png"),
    )
    check_gif(tmp_path / "gif.gif", 2)
    plt.close("all")
