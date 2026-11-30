    # -*- coding: utf-8 -*-

    import numpy as np
    from typing import Union
    from typing import Optional


    def get_indice(self, coordinate: Optional[np.ndarray] = None) -> Union[np.ndarray, int]:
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
    # -*- coding: utf-8 -*-

    import numpy as np


    def is_exist(self, coordinate: np.ndarray) -> bool:
        """Check the existence of a node defined by its coordinates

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

        return np.any(dist_node < self.delta)
