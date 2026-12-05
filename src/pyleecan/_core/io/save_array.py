"""Saving of an array of any dimension in a csv file."""

import numpy as np


def save_array(
    file: str,
    data,
    fmt: str = "%7.2f",
    delimiter: str = ",",
    header: str = "data",
    slice="slice",
    sep: str = ":",
) -> None:
    """Function to save numpy nD arrays. Therefore the array is sliced except for
    the last 2 dimenions.

    Parameters
    ----------

    file: str
        the save filename
    data : ndarray
        Array to save

    header: str
        some file header string

    sep: str
        seperator that delimits the shape information in the header

    delimiter: str
        data delimiter

    fmt: str
        string to define the output number format that is passed to numpy.savetext
    slice : str
        Text written before the indices of each slice

    Returns
    -------

    None
    """
    # Write the array to disk
    with open(file, "w", encoding="utf-8") as outfile:
        # writing a header to get the shape while loading
        outfile.write(f"#{header}{sep}{data.shape}\n")

        # iterating through ndarray except and write slices of the last 2 dims
        if len(data.shape) > 2:
            d = len(data.shape) - 2
            for i in np.ndindex(data.shape[:d]):
                # writing a break to indicate different slices...
                outfile.write(f"#{slice}{sep}{i}\n")
                np.savetxt(outfile, data[i], delimiter=delimiter, fmt=fmt)
        else:
            np.savetxt(outfile, data, delimiter=delimiter, fmt=fmt)
