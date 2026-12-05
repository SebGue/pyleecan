"""Orthogonal matching pursuit: recovery of an undersampled signal."""

from math import floor

import numpy as np

from pyleecan._core.lazy_modules import scipy_fft
from pyleecan._core.optional_module import OptionalModule

linear_model = OptionalModule("sklearn.linear_model", "omp")
"""sklearn.linear_model, imported when it is used (extra omp)"""
from pyleecan.scidatatool.data_1d import Data1D


def comp_DST(n: int) -> np.ndarray:
    """
    Compute the matrix of sinusoids, stacked as the columns of DST, with normed columns
    The first null component is removed because it would
    be redondant with the first component of the DCT's matrix.

    Return:
    DST: ndarray of shape (n,n-1)
    """

    f = 0.5 * np.arange(n)
    t = np.linspace(0, 1, n, endpoint=False)

    DST = np.sin(2 * np.pi * np.outer(f, t))

    # Norm the columns
    DST = 2 * (1 / np.sqrt(2 * n)) * DST

    # Remove the first null component
    DST = DST[:, 1:]

    return DST


def comp_undersampling(
    K: float, Time: Data1D, seed: int = 42
) -> tuple[np.ndarray, Data1D]:
    """
    Compute an undersampled Data1D object with a percentage K of the initial samples.

    Parameters
    ----------
    K : float
        Part of the samples to keep (between 0 and 1)
    Time : Data1D
        Time axis to sample
    seed : int
        Seed of the random numbers

    Returns
    -------
    M : ndarray
        Indices of the observed samples of Time
    Time_under : Data1D
        Undersampled time axis
    """

    assert K <= 1 and K >= 0, f"K = {K} is not a percentage"

    if Time.values is None:
        raise ValueError("comp_undersampling needs the values of the Time axis")
    n = len(Time.values)
    m = floor(K * n)

    np.random.seed(seed)
    M = np.random.choice(n, m, replace=False)
    M.sort()
    M = np.asarray(M)

    time_under = Time.values[M]

    Time_under = Data1D(
        name=Time.name,
        unit=Time.unit,
        values=time_under,
    )

    return M, Time_under


def comp_dictionary(n: int, M: np.ndarray) -> np.ndarray:
    """
    Construct the dictionary on which the signal is decomposed.

    Parameters
    ----------
    n : int
        Length of the time vector
    M : ndarray
        Indices of the observations of the undersampled signal

    Returns
    -------
    dictionary : ndarray
        Concatenation of the matrices of the DCT and of the DST
    """

    DCT = scipy_fft.idct(np.identity(n), type=2, norm="ortho", axis=0)
    DCT = DCT[M]

    # DST with normed columns
    # The first null component is removed in comp_DST
    DST = comp_DST(n)
    DST = DST[M]

    dictionary = np.concatenate([DCT, DST], axis=1)

    return dictionary


def comp_undersampled_axe(Time: Data1D, Time_under: Data1D) -> np.ndarray:
    """
    Compute the ndarray M of indices of the undersampled signal such that:
    Time_under.value = Time.value[M].

    This funtion assumes the elements of Time_under.value are elements of Time.value
    """

    # Extract the ndarray time vectors
    time_under = Time_under.values
    time = Time.values
    if time is None or time_under is None:
        raise ValueError("comp_undersampled_axe needs the values of both axes")

    # Element wise comparison and selection of indices
    M = np.arange(len(time))
    M = M[np.isin(time, time_under)]

    return M


def omp(
    Y: np.ndarray,
    M: np.ndarray,
    n: int,
    n_coefs: int | None = None,
    precompute: bool = True,
    dictionary=None,
    return_path: bool = False,
) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    """
    Given Y of shape (len(M),n_targets), recover n_targets signals (of length len(M)) with joint sparsity.
    Each signal - column of Y - is the signal's observation on the support M.

    Parameters
    ----------
    Y : ndarray
        Matrix (len(M), n_targets) of the joint sparse signals
    M : ndarray
        Indices of the observations of the signals
    n : int
        Length of the grid on which the signal is undersampled
    n_coefs : int, optional
        Number of atoms of the dictionary used to decompose the signals (None: 10 % of n)
    precompute : bool
        True to compute the Gram matrix before (faster for large Y)
    dictionary : tuple of ndarray, optional
        Dictionary of the samples and dictionary of the signal (None: cosines and sines)
    return_path : bool
        True to return the solution of each step

    Returns
    -------
    Y_full : ndarray
        Matrix (n, n_targets) of the recovered signals
    n_iters : int
        Number of steps (return_path only)
    """

    if dictionary is None:
        dictionary_decomp = comp_dictionary(n, M)
        dictionary_synth = comp_dictionary(n, np.arange(n))
    else:
        dictionary_decomp, dictionary_synth = dictionary

    # Compute the sparse decomposition of the signals with the scikit-learn
    # This implementation can only be used on real-valued signals, it uses a Cholesky factorization

    if return_path:
        sparse_decomposition, n_iters = linear_model.orthogonal_mp(
            X=dictionary_decomp,
            y=Y,
            n_nonzero_coefs=n_coefs,
            precompute=precompute,
            return_path=return_path,
        )
    else:
        sparse_decomposition = linear_model.orthogonal_mp(
            X=dictionary_decomp, y=Y, n_nonzero_coefs=n_coefs, precompute=precompute
        )

    Y_full = dictionary_synth @ sparse_decomposition

    if return_path:
        return Y_full, n_iters
    else:
        return Y_full
