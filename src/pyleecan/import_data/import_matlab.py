from __future__ import annotations

import os

import numpy as np

from pyleecan._core.lazy_modules import scipy_io
from pyleecan._core.errors import MatFileError
from pyleecan.import_data.import_matrix import ImportMatrix


class ImportMatlab(ImportMatrix):
    """Import the data from a mat file

    Attributes
    ----------
    file_path : str
        Path of the file to load
        Default: ""
    var_name : str
        Name of the variable to load
        Default: ""
    """

    file_path: str = ""
    """Path of the file to load"""
    var_name: str = ""
    """Name of the variable to load"""

    # Inlined from Methods.Import.ImportMatlab.get_data
    def get_data(self):
        """Return the value from the .mat file

        Parameters
        ----------
        self : ImportMatlab
            An ImportMatlab object

        Returns
        -------
        value : ?
            Loaded data
        """

        if self.file_path[-4:] != ".mat":
            self.file_path += ".mat"
        if not os.path.isfile(self.file_path):
            raise MatFileError("ERROR: The mat file doesn't exist " + self.file_path)

        data_dict = scipy_io.loadmat(self.file_path)
        if self.var_name not in data_dict:
            raise MatFileError(
                "ERROR: The variable "
                + self.var_name
                + " is not available in the file "
                + self.file_path
            )

        return np.squeeze(data_dict[self.var_name])
