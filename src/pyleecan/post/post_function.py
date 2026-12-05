"""Post-processing from a user-defined function."""

from __future__ import annotations

from typing import Any, Callable

from pyleecan.post.post import Post


class PostFunction(Post):
    """Post-processing from a user-defined function

    Attributes
    ----------
    run : function or None
        Post-processing that takes an output in argument
        Default: None
    """

    run: Callable[..., Any] | None = None
    """Post-processing that takes an output in argument"""
