"""Animations of matplotlib figures."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from pyleecan._core.lazy_modules import imageio

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def figure_to_rgb(fig: Figure) -> np.ndarray:
    """Draw a figure and return its image.

    Parameters
    ----------
    fig : Figure
        Figure to draw

    Returns
    -------
    image : ndarray
        Colors of the pixels (height, width, 3)
    """
    canvas: Any = fig.canvas
    canvas.draw()
    return np.array(canvas.buffer_rgba(), dtype="uint8")[:, :, :3]


def save_gif(path: str, images: list[np.ndarray], fps: float) -> None:
    """Save images as an animation.

    Parameters
    ----------
    path : str
        Path of the gif file
    images : [ndarray]
        Images of the animation
    fps : float
        Number of images per second
    """
    writer: Any = imageio
    writer.mimsave(path, images, format="GIF-PIL", fps=fps)
