"""Abstract class for post-processing defined in the method run."""

from __future__ import annotations

from pyleecan.post.post import Post


class PostMethod(Post):
    """Abstract class for post-processing defined in the method run

    Attributes
    ----------
    """

    def run(self, output):
        """Method to raise an NotImplementedError"""
        raise NotImplementedError
