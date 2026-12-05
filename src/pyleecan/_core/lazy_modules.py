"""Libraries imported when they are used: they cost more than pyleecan itself.

``from pyleecan._core.lazy_modules import plt`` is used as ``import matplotlib.pyplot as plt``: the
module is imported by the first access to one of its names. The type checker sees the real
modules.

The optional dependencies are ``OptionalModule``: a missing one names the extra which installs it.

Checked by ``tests/conventions/test_imports.py``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.optional_module import LazyModule, OptionalModule

if TYPE_CHECKING:
    import ezdxf
    import imageio
    import matplotlib.animation as mpl_animation
    import matplotlib.colors as mpl_colors
    import matplotlib.image as mpl_image
    import matplotlib.lines as mpl_lines
    import matplotlib.patches as mpl_patches
    import matplotlib.pyplot as plt
    import meshio
    import mpl_toolkits.mplot3d as mplot3d
    import mpl_toolkits.mplot3d.art3d as mpl_art3d
    import pandas as pd
    import pyuff
    import pyvista as pv
    import scipy.fft as scipy_fft
    import scipy.integrate as scipy_integrate
    import scipy.interpolate as scipy_interpolate
    import scipy.io as scipy_io
    import scipy.optimize as scipy_optimize
    import scipy.signal as scipy_signal
    import scipy.stats as scipy_stats
    import sympy
    import vtkmodules.vtkCommonDataModel as vtk_data_model
else:
    ezdxf = LazyModule("ezdxf")
    imageio = OptionalModule("imageio", "gif")
    mpl_animation = LazyModule("matplotlib.animation")
    mpl_colors = LazyModule("matplotlib.colors")
    mpl_image = LazyModule("matplotlib.image")
    mpl_lines = LazyModule("matplotlib.lines")
    mpl_patches = LazyModule("matplotlib.patches")
    plt = LazyModule("matplotlib.pyplot")
    meshio = OptionalModule("meshio", "mesh")
    mpl_art3d = LazyModule("mpl_toolkits.mplot3d.art3d")
    mplot3d = LazyModule("mpl_toolkits.mplot3d")
    pd = LazyModule("pandas")
    pyuff = OptionalModule("pyuff", "mesh")
    pv = OptionalModule("pyvista", "mesh")
    scipy_fft = LazyModule("scipy.fft")
    scipy_integrate = LazyModule("scipy.integrate")
    scipy_interpolate = LazyModule("scipy.interpolate")
    scipy_io = LazyModule("scipy.io")
    scipy_optimize = LazyModule("scipy.optimize")
    scipy_signal = LazyModule("scipy.signal")
    scipy_stats = LazyModule("scipy.stats")
    sympy = OptionalModule("sympy", "motorcad")
    vtk_data_model = OptionalModule("vtkmodules.vtkCommonDataModel", "mesh")

__all__ = [
    "ezdxf",
    "imageio",
    "meshio",
    "mpl_animation",
    "mpl_art3d",
    "mpl_colors",
    "mpl_image",
    "mpl_lines",
    "mpl_patches",
    "mplot3d",
    "pd",
    "plt",
    "pv",
    "pyuff",
    "scipy_fft",
    "scipy_integrate",
    "scipy_interpolate",
    "scipy_io",
    "scipy_optimize",
    "scipy_signal",
    "scipy_stats",
    "sympy",
    "vtk_data_model",
]
