# v2
# Experimental pydantic model generated from Generator/ClassesRef/Elmer/ElmerResults.csv
"""Generated experimental pydantic model; do not edit by hand."""

from __future__ import annotations

import os
from typing import Any, ClassVar

import numpy as np
from pydantic import Field

from pyleecan.classes_common.logger_context import get_logger
from pyleecan.Classes_pydantic.elmer.elmer import Elmer


class ElmerResults(Elmer):
    """Class to get 'SaveScalars' and 'SaveLine' data

    Attributes
    ----------
    data : dict or None
        Dict with simulation results
        Default: {}
    file : str
        Filename of the results data file
        Default: ""
    usecols : list
        List integers (starting with 1) of columns to load. If usecols is not set all columns are loaded.
        Default: []
    columns : list
        List of columns data names
        Default: []
    is_scalars : bool
        Determin if data are 'SaveScalars' data, else 'SaveLine' data are assumed
        Default: False
    """

    data: dict[str, Any] = Field(default_factory=dict)
    """Dict with simulation results"""
    file: str = ""
    """Filename of the results data file"""
    usecols: list[Any] = Field(default_factory=list)
    """List integers (starting with 1) of columns to load. If usecols is not set all columns are loaded."""
    columns: list[Any] = Field(default_factory=list)
    """List of columns data names"""
    is_scalars: bool = False
    """Determin if data are 'SaveScalars' data, else 'SaveLine' data are assumed"""

    _package: ClassVar[str] = "Elmer"
    """Name of the package of the legacy class module"""

    # Inlined from Methods.Elmer.ElmerResults.get_data
    def get_data(self) -> None:
        """Method to return the Elmer simulation results

        Parameters
        ----------
        self : ElmerResults
            An ElmerResults object

        Returns
        -------
        data : list
            list of data

        """
        # check if data are loaded
        if not self.data:
            self.load_data()

    # Inlined from Methods.Elmer.ElmerResults.load_columns
    def load_columns(self):
        """Method to load the names of the columns data of the Elmer simulation results

        Parameters
        ----------
        self : ElmerResults
            An ElmerResults object

        """
        pass

    # Inlined from Methods.Elmer.ElmerResults.load_data
    def load_data(self) -> bool:
        """Method to load the Elmer simulation results (as an alternative for direct input)

        Parameters
        ----------
        self : ElmerResults
            An ElmerResults object

        Returns
        -------
        success : bool
            True if the data are loaded (False: no file or no data)

        """
        # TODO allow relative path
        filename = self.file

        # some first checks
        logger = get_logger(self)
        if filename is None:
            logger.warning("Filename (self.file) not defined.")
            return False
        if not os.path.exists(filename):
            logger.warning(f"Filename '{filename}' not found.")
            return False

        # load raw data
        usecols = self.usecols if self.usecols else None
        data = np.loadtxt(filename, unpack=False, usecols=usecols)
        data_size = data.shape[1]

        # check if columns names are avialable and get names in case
        if not self.columns:
            # TODO try to load names first
            logger.warning(f"Columns names not defined. Setting integers as names.")
            if not self.usecols:
                self.columns = [x + 1 for x in range(data_size)]
                self.usecols = self.columns
            else:
                self.columns = self.usecols

        # set data dict
        for k in range(min(len(self.columns), len(self.usecols))):
            i = self.usecols[k] - 1  # self.usecols starts with 1
            key = self.columns[k]
            if i < data_size and i >= 0:  # check index range
                self.data[key] = data[:, i]
            else:
                self.data[key] = None

        """
        # This order must match lines.dat.names
        # 1: Time step
        # 2: Iteration step
        # 3: Boundary condition
        # 4: Node index
        # 5: coordinate 1
        # 6: coordinate 2
        # 7: coordinate 3

        # 8: magnetic flux density 1
        # 9: magnetic flux density 2
        # 10: magnetic flux density 3
        # 11: magnetic flux density e 1
        # 12: magnetic flux density e 2
        # 13: magnetic flux density e 3
        Br_list = []
        Bt_list = []
        theta_list = []

        for i in range(skip_steps, steps + 1):
            index = np.where(data == i)
            data_step = data[index[0]]
            rho = np.sqrt(data_step[:, 1] ** 2 + data_step[:, 2] ** 2)
            theta = np.arctan2(data_step[:, 2], data_step[:, 1])
            Br1 = np.multiply(data_step[:, 3], np.cos(theta)) + np.multiply(
                data_step[:, 4], np.sin(theta)
            )
            Bt1 = -np.multiply(data_step[:, 3], np.sin(theta)) + np.multiply(
                data_step[:, 4], np.cos(theta)
            )
            max_theta = np.max(theta)
            min_theta = np.min(theta)
            data_step_polar = np.stack((rho, theta, Br1, Bt1), axis=-1)
            data_step_polar = data_step_polar[data_step_polar[:, 1].argsort()]
            cs_r = CubicSpline(data_step_polar[:, 1], data_step_polar[:, 2])
            cs_t = CubicSpline(data_step_polar[:, 1], data_step_polar[:, 3])
            theta_fine = np.linspace(min_theta, max_theta, num=int(2880 / fractions))
            Br_list.append(cs_r(theta_fine))
            Bt_list.append(cs_t(theta_fine))
            theta_list.append(theta_fine)

    
        """
        return True
