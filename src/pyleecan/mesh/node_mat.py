"""Class to define nodes coordinates and getter."""

from __future__ import annotations

from typing import ClassVar, Optional, Union

import numpy as np
from pydantic import Field

from pyleecan._core.pyleecan_model import NDArray, PyleecanModel


class NodeMat(PyleecanModel):
    """Class to define nodes coordinates and getter.

    Attributes
    ----------
    coordinate : ndarray, default array([], dtype=float64)
        Nodes coordinates
    nb_node : int, default 0
        Total number of nodes
    delta : float, default 1e-10
        Sensibility for node searching
    indice : ndarray, default array([], dtype=int64)
        Nodes unique indices
    """

    _none_is_default: ClassVar[tuple[str, ...]] = ("coordinate", "indice")
    """Fields whose None (files of v1) is their default"""

    coordinate: NDArray = Field(default_factory=lambda: np.array([]))
    """Nodes coordinates"""
    nb_node: int = 0
    """Total number of nodes"""
    delta: float = 1e-10
    """Sensibility for node searching"""
    indice: NDArray = Field(default_factory=lambda: np.array([], dtype=int))
    """Nodes unique indices"""

    def add_node(self, coordinate: np.typing.ArrayLike) -> Union[None, int]:
        """Add a new node defined by its coordinates to the NodeMat
        (if a node of this coordinate already exist, do nothing).

        Parameters
        ----------
        self : NodeMat
            an NodeMat object
        coordinate : ArrayLike
            The list of coordinates (length must match mesh dimension)

        Returns
        -------
        Union[None,int]
            Index of the new node or None if the node already exists
        """
        if self.is_exist(np.asarray(coordinate)):
            return None

        # Empty coordinate case
        if self.coordinate.size == 0:
            self.coordinate = np.array([coordinate])
            self.nb_node = 1
            self.indice = np.array([0], dtype=np.int32)

            return 0

        # Add node only if it doesn't already exist
        self.coordinate = np.vstack((self.coordinate, coordinate))
        new_index = np.max(self.indice) + 1
        self.indice = np.concatenate((self.indice, np.array([new_index])))
        self.nb_node += 1

        return new_index

    def get_coord(self, node_indices: np.typing.ArrayLike) -> np.ndarray:
        """Return the coordinates of node(s).

        Parameters
        ----------
        node_indices : ArrayLike
            Array of node indices

        Returns
        -------
        np.ndarray
            Array of node coordinates
        """

        # Extract position of the given node indices in the index vector
        indice = np.asarray(self.indice)
        coord_indices = [
            (indice == index).nonzero()[0][0] for index in np.asarray(node_indices)
        ]

        return self.coordinate[coord_indices]

    def get_indice(
        self, coordinate: Optional[np.ndarray] = None
    ) -> Union[np.ndarray, int]:
        """Return the coordinates of node(s).

        Parameters
        ----------
        self : NodeMat
            an NodeMat object
        coordinate : Optional[np.ndarray]
            a node coordinate

        Returns
        -------
        Union[np.ndarray, int]
            Index of the provided node coordinates or every indices
        """

        if coordinate is None:
            return self.indice

        # The distance-based method is more time-consuming, but could provide a tolerance in the search of the node.
        # Compute the distance between nodes coordinates and the given ones
        dist_node = np.linalg.norm(self.coordinate - coordinate, axis=1)
        index_min = np.argmin(dist_node)
        if dist_node[index_min] < self.delta:
            return self.indice[index_min]
        else:
            raise ValueError(
                f"The node with coordinate {coordinate} has not been retrieved with tolerance {self.delta}, increasing the tolerance value may solve the issue."
            )

    def is_exist(self, coordinate: np.ndarray) -> bool:
        """Check the existence of a node defined by its coordinates.

        Parameters
        ----------
        self : NodeMat
            an NodeMat object
        coordinate : ndarray
            coordinate of the node

        Returns
        -------
        bool
            True if the element already exist
        """

        if self.nb_node == 0:
            return False

        # Compute the distance between the node coordinates and the provided coordinate
        dist_node = np.linalg.norm(self.coordinate - coordinate, axis=1)

        return bool(np.any(dist_node < self.delta))
