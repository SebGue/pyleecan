"""Generated classes of the post sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.Classes_pydantic.post import Post``.
"""

from typing import TYPE_CHECKING

from ...classes_common.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from .post import Post as Post
    from .post_function import PostFunction as PostFunction
    from .post_lut import PostLUT as PostLUT
    from .post_method import PostMethod as PostMethod
    from .post_plot import PostPlot as PostPlot

__all__ = [
    "Post",
    "PostFunction",
    "PostLUT",
    "PostMethod",
    "PostPlot",
]

__getattr__, __dir__ = lazy_classes(
    __name__,
    {
        "Post": "post",
        "PostFunction": "post_function",
        "PostLUT": "post_lut",
        "PostMethod": "post_method",
        "PostPlot": "post_plot",
    },
)
