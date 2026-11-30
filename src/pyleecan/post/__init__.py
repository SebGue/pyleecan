"""Generated classes of the post sub-package.

The classes are imported from their module on first access, to avoid import
cycles: ``from pyleecan.post import Post``.
"""

from typing import TYPE_CHECKING

from pyleecan._core.lazy_classes import lazy_classes

if TYPE_CHECKING:
    from pyleecan.post.post import Post
    from pyleecan.post.post_function import PostFunction
    from pyleecan.post.post_lut import PostLUT
    from pyleecan.post.post_method import PostMethod
    from pyleecan.post.post_plot import PostPlot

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
