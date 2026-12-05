from __future__ import annotations

from collections.abc import Callable
from typing import Any

from pyleecan.post.post import Post


class PostFunction(Post):
    """Post-processing from a user-defined function.

    Attributes
    ----------
    run : function or None, default None
        Post-processing that takes an output in argument
    """

    run: Callable[..., Any] | None = None
