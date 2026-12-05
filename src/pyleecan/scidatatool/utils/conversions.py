"""Conversions of units, axes and coordinates."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from pyleecan._core.errors import UnitError
from pyleecan.scidatatool.utils.fft_functions import (
    comp_fft_freqs,
    comp_fft_time,
    comp_nthoctave_axis,
)

if TYPE_CHECKING:
    pass


unit_symbols = [
    ("dimless", 1.0, (0, 0, 0, 0, 0, 0)),  # dimensionless
    ("degC", 1.0, (0, 0, 0, 1, 0, 0)),  # degree Celsius
    ("rad", 1.0, (0, 0, 0, 0, 1, 0)),  # radians
    ("°", np.pi / 180, (0, 0, 0, 0, 1, 0)),  # degree (angle)
    ("rpm", 2 * np.pi / 60, (0, 0, -1, 0, 1, 0)),  # rotation per minute
    ("min", 60.0, (0, 0, 1, 0, 0, 0)),  # minute
    ("Ohm", 1.0, (1, 2, -3, 0, 0, -2)),  # Ohm
    ("At", 1.0, (0, 0, 0, 0, 0, 1)),  # Ampere-tour
    ("Wb", 1.0, (1, 2, -2, 0, 0, -1)),  # Weber
    ("Mx", 1.0e-8, (1, 2, -2, 0, 0, -1)),  # Maxwell
    ("Hz", 1.0, (0, 0, -1, 0, 0, 0)),  # Herz
    ("Pa", 1.0, (1, -1, -2, 0, 0, 0)),  # Pascal
    ("g", 1.0e-3, (0, 1, 0, 0, 0, 0)),  # gram
    ("s", 1.0, (0, 0, 1, 0, 0, 0)),  # second
    ("h", 3600.0, (0, 0, 1, 0, 0, 0)),  # hour
    #    ("K",       1.0, (0,0,0,1,0,0)),   # Kelvin
    ("A", 1.0, (0, 0, 0, 0, 0, 1)),  # Ampere
    ("J", 1.0, (1, 2, -2, 0, 0, 0)),  # Joule
    ("W", 1.0, (1, 2, -3, 0, 0, 0)),  # Watt
    ("N", 1.0, (1, 1, -2, 0, 0, 0)),  # Newton
    ("C", 1.0, (0, 0, 1, 0, 0, 1)),  # Coulomb
    ("T", 1.0, (1, 0, -2, 0, 0, -1)),  # Tesla
    ("G", 1.0e-4, (1, 0, -2, 0, 0, -1)),  # Gauss
    ("V", 1.0, (1, 2, -3, 0, 0, -1)),  # Volt
    ("F", 1.0, (-1, -2, 4, 0, 0, 2)),  # Farrad
    ("H", 1.0, (1, -2, -2, 0, 0, -2)),  # Henry
    ("m", 1.0, (1, 0, 0, 0, 0, 0)),  # meter
]
"""Units: (symbol, factor to SI, exponents of the base units)"""


unit_prefixes = {
    "Y": 1e24,
    "Z": 1e21,
    "E": 1e18,
    "P": 1e15,
    "T": 1e12,
    "G": 1e9,
    "M": 1e6,
    "k": 1e3,
    "h": 1e2,
    "da": 1e1,
    "": 1.0,
    "d": 1e-1,
    "c": 1e-2,
    "m": 1e-3,
    "µ": 1e-6,  # ('MICRO SIGN' U+00B5)
    "u": 1e-6,
    "μ": 1e-6,  # ('GREEK SMALL LETTER MU' U+03BC)
    "n": 1e-9,
    "p": 1e-12,
    "f": 1e-15,
    "a": 1e-18,
    "z": 1e-21,
    "y": 1e-24,
}
"""{prefix of a unit: factor}"""


def get_dim_prefix(unit_str):
    """Dimensions and prefix (with the factor to SI) of a unit."""
    if unit_str == "":
        unit_str = "dimless"
    p = 1  # power of the unit
    dim = None
    for key in unit_symbols:
        if key[0] in unit_str:
            if unit_str.rsplit(key[0], 1)[1].isdigit():
                p = int(unit_str.rsplit(key[0], 1)[1])
            dim = [p * d for d in key[2]]
            prefix_str = unit_str.rsplit(key[0], 1)[0]
            if prefix_str in unit_prefixes:
                prefix = (unit_prefixes[prefix_str] * key[1]) ** p
            else:
                raise UnitError("Prefix " + prefix_str + " unknown")
            break
    if not dim:
        raise UnitError("Unit " + unit_str + " unknown")
    return (dim, prefix)


def get_unit_derivate(unit_str, axis_unit):
    """Unit of the derivative of a quantity along an axis."""
    unit_str = unit_str.replace("*", "").replace(" ", "").replace("^", "")
    if axis_unit == "Hz":
        axis_unit = "s"
    if axis_unit == "rad":
        axis_unit = "m"
    p = 0
    if "/" in unit_str:
        unit_num = unit_str.split("/")[0]
        unit_denom = unit_str.split("/")[1]
    else:
        unit_num = unit_str
        unit_denom = ""
    if axis_unit in unit_num:
        p = 1
        if unit_num.rsplit(axis_unit, 1)[1].isdigit():
            p = int(unit_num.rsplit(axis_unit, 1)[1])
        p_new = p - 1
        # Case axis_unit must be withdrawn
        if p_new == 0:
            unit_str = unit_str.replace(axis_unit, "")
        elif p_new == 1:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit)
        else:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit + str(p_new))
    elif axis_unit in unit_denom:
        p = 1
        if unit_denom.rsplit(axis_unit, 1)[1].isdigit():
            p = int(unit_denom.rsplit(axis_unit, 1)[1])
        p_new = p + 1
        # Case p was 1
        if p_new == 2:
            unit_str = unit_str.replace(axis_unit, axis_unit + "2")
        elif p_new == 1:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit)
        else:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit + str(p_new))
    else:
        # Case axis_unit was not in unit_str
        if unit_denom != "":
            unit_str += axis_unit
        else:
            unit_str += "/" + axis_unit
    return unit_str


def get_unit_integrate(unit_str, axis_unit):
    """Unit of the integral of a quantity along an axis."""
    unit_str = unit_str.replace("*", "").replace(" ", "").replace("^", "")
    if axis_unit == "Hz":
        axis_unit = "s"
    if axis_unit == "rad":
        axis_unit = "m"
    p = 0
    if "/" in unit_str:
        unit_num = unit_str.split("/")[0]
        unit_denom = unit_str.split("/")[1]
    else:
        unit_num = unit_str
        unit_denom = ""
    if axis_unit in unit_num:
        p = 1
        if unit_num.rsplit(axis_unit, 1)[1].isdigit():
            p = int(unit_num.rsplit(axis_unit, 1)[1])
        p_new = p + 1
        # Case p was 1
        if p_new == 2:
            unit_str = unit_str.replace(axis_unit, axis_unit + "2")
        elif p_new == 1:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit)
        else:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit + str(p_new))
    elif axis_unit in unit_denom:
        p = 1
        if unit_denom.rsplit(axis_unit, 1)[1].isdigit():
            p = int(unit_denom.rsplit(axis_unit, 1)[1])
        p_new = p - 1
        # Case axis_unit must be withdrawn
        if p_new == 0:
            unit_denom = unit_denom.replace(axis_unit, "")
            if unit_denom == "":
                unit_str = unit_num
            else:
                unit_str = unit_str.replace(axis_unit, "")
        elif p_new == 1:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit)
        else:
            unit_str = unit_str.replace(axis_unit + str(p), axis_unit + str(p_new))
    else:
        # Case axis_unit was not in unit_str
        if unit_denom != "":
            unit_str = unit_num + axis_unit + "/" + unit_denom
        else:
            unit_str += axis_unit
    return unit_str


def convert(values: np.ndarray, unit1: str, unit2: str):
    """Converts values from unit1 to unit2.

    Parameters
    ----------
    values: ndarray
        Values of the field to convert
    unit1: str
        start unit
    unit2: str
        final unit

    Returns
    -------
    ndarray of the converted field
    """
    # Critical band to frequency conversion (for acoustic loudness)
    # Traunmüller, H. (1990). "Analytical expressions for the tonotopic sensory scale".
    # The Journal of the Acoustical Society of America. 88: 97. doi:10.1121/1.399849
    if unit1 == "Bark" and unit2 == "Hz":
        return 1960 * (values + 0.53) / (26.28 - values)
    elif unit1 == "Hz" and unit2 == "Bark":
        return (26.81 * values / (1960 + values)) - 0.53
    elif unit1 == "dimless" and unit2 == "" or unit1 == "" and unit2 == "dimless":
        return values
    # Generic conversion
    else:
        unit1_save = unit1
        unit2_save = unit2
        # Format the strings
        unit1 = unit1.replace("*", "").replace(" ", "").replace("^", "")
        unit2 = unit2.replace("*", "").replace(" ", "").replace("^", "")
        # Unit1 parsing
        if "/" in unit1:
            dim1_denom, prefix1_denom = get_dim_prefix(unit1.split("/")[1])
            unit1 = unit1.split("/")[0]
        else:
            dim1_denom = [0, 0, 0, 0, 0, 0]
            prefix1_denom = 1.0
        dim1_num, prefix1_num = get_dim_prefix(unit1)
        # Unit2 parsing
        if "/" in unit2:
            dim2_denom, prefix2_denom = get_dim_prefix(unit2.split("/")[1])
            unit2 = unit2.split("/")[0]
        else:
            dim2_denom = [0, 0, 0, 0, 0, 0]
            prefix2_denom = 1.0
        dim2_num, prefix2_num = get_dim_prefix(unit2)
        # Check compatibility
        dim1 = [i - j for i, j in zip(dim1_num, dim1_denom, strict=True)]
        dim2 = [i - j for i, j in zip(dim2_num, dim2_denom, strict=True)]
        if dim1 != dim2:
            raise UnitError(
                "Units " + unit1_save + " and " + unit2_save + " do not match"
            )
        else:
            return (
                values * (prefix1_num / prefix1_denom) / (prefix2_num / prefix2_denom)
            )


def to_dB(values: np.ndarray, unit: str, ref_value: float = 1.0):
    """Converts values into dB normalized with ref_value.

    Parameters
    ----------
    values: ndarray
        Values of the field to convert
    unit: str
        Unit
    ref_value: float
        Reference value

    Returns
    -------
    ndarray of the converted field
    """
    if ref_value != 1:
        if isinstance(values, np.ndarray):
            values[values < ref_value] = ref_value
        else:
            values = max(values, ref_value)
    mask = values != 0
    try:
        convert(values, unit, "W")
        values_dB = 10.0 * np.where(
            mask, np.log10(values / ref_value, where=mask, out=None), 0
        )
    except UnitError:  # Not a power: a field quantity (20 log10)
        values_dB = 20.0 * np.where(
            mask, np.log10(values / ref_value, where=mask, out=None), 0
        )
    return values_dB


def to_dBA(values: np.ndarray, freqs: np.ndarray, unit: str, ref_value: float = 1.0):
    """Converts values into dBA (requires frequency vector).

    Parameters
    ----------
    values: array
        Values of the field to convert (must be 1D)
    freqs: array
        Frequency vector
    unit: str
        Unit
    ref_value: float
        Reference value

    Returns
    -------
    ndarray of the converted field
    """
    values = to_dB(values, unit, ref_value)
    return dB_to_dBA(values, freqs)


def dB_to_dBA(values: np.ndarray, freqs: np.ndarray, noct=None):
    """Converts values from dB into dBA (requires frequency vector).

    Parameters
    ----------
    values: array
        Values of the field to convert (must be 1D)
    freqs: array
        Frequency vector
    noct : int, optional
        Not None for the weighting of the 1/3 octave bands (None: formula)

    Returns
    -------
    ndarray of the converted field
    """
    if noct is not None:
        freqs_ref = [
            12.5,
            16,
            20,
            25,
            31.5,
            40,
            50,
            63,
            80,
            100,
            125,
            160,
            200,
            250,
            315,
            400,
            500,
            630,
            800,
            1000,
            1250,
            1600,
            2000,
            2500,
            3150,
            4000,
            5000,
            6300,
            8000,
            10000,
            12500,
            16000,
            20000,
        ]
        Aweight = [
            -63.4,
            -56.7,
            -50.5,
            -44.7,
            -39.4,
            -34.6,
            -30.2,
            -26.2,
            -22.5,
            -19.1,
            -16.1,
            -13.4,
            -10.9,
            -8.6,
            -6.6,
            -4.8,
            -3.2,
            -1.9,
            -0.8,
            0,
            0.6,
            1,
            1.2,
            1.3,
            1.2,
            1,
            0.5,
            -0.1,
            -1.1,
            -2.5,
            -4.3,
            -6.6,
            -9.3,
        ]
        mask = np.argwhere(freqs in freqs_ref)
        Aweight = np.take(Aweight, mask)
    else:
        freq2 = np.square(freqs)
        freq2[freq2 == 0] = np.nan
        RA = (
            12200.0**2
            * freq2**2
            / (
                (freq2 + 20.6**2)
                * np.sqrt((freq2 + 107.7**2) * (freq2 + 737.0**2))
                * (freq2 + 12200.0**2)
            )
        )
        Aweight = 2.0 + 20.0 * np.log10(RA)
        Aweight[np.isnan(Aweight)] = -100  # replacing NaN by -100 dB
        values_dBA = values + Aweight
        return values_dBA


def to_noct(values: np.ndarray, freqs: np.ndarray, noct: int = 3):
    """Converts values into 1/nth octave band (requires frequency vector).

    Parameters
    ----------
    values: array
        Values of the field to convert (must be 1D)
    freqs: array
        Frequency vector
    noct: int
        Requested octave band

    Returns
    -------
    ndarray of the converted field
    """
    # Compute the 1/n octave axis
    f_oct = comp_nthoctave_axis(noct, freqs[0], freqs[-1])
    # Compute sum over each interval
    freqbds = [f / (2 ** (1.0 / (2.0 * noct))) for f in f_oct]
    freqbds.append(freqbds[-1])
    # freqbds = [0] + f_oct
    values_oct = []
    N = np.zeros(len(freqbds) - 1)
    for i in range(len(freqbds) - 1):
        f1 = freqbds[i]
        f2 = freqbds[i + 1]
        indices = np.argwhere((freqs >= f1) & (freqs <= f2))
        N[i] = len(indices)
        if len(indices) == 0:
            values_oct.append(0)
        else:
            values2 = np.take(values, indices)
            if np.sum(values2) == 0:
                values_oct.append(0)
            else:
                values_oct.append(np.sqrt(np.sum(values2**2)))
    values = np.array(values_oct)
    # Apply bin correction factor for when centre frequencies are not integer
    # multiples of the bandwicth (BW)
    df_fft = freqs[1] - freqs[0]
    BW = np.zeros(len(freqbds) - 1)
    for i in range(len(freqbds) - 1):
        BW[i] = freqbds[i + 1] - freqbds[i]
    for i in range(len(freqbds) - 1):
        if (N[i] != 0) and (np.floor(BW[i] / df_fft) <= N[i]):
            values[i] = values[i] * (BW[i] / (df_fft * N[i])) ** 0.5
    return [values, np.array(f_oct)]


def xyz_to_rphiz(values: np.ndarray):
    """Converts axis values from cartesian coordinates into cylindrical coordinates.

    Parameters
    ----------
    values: array
        Values of the axis to convert (Nx3)

    Returns
    -------
    ndarray of the axis (Nx3)
    """

    x = values[:, 0]
    y = values[:, 1]
    z = values[:, 2]

    affixe = x + 1j * y
    r = np.abs(affixe)
    phi = (np.angle(affixe) + 2 * np.pi) % (2 * np.pi)

    return np.column_stack((r, phi, z))


def rphiz_to_xyz(values: np.ndarray):
    """Converts axis values from cylindrical coordinates into cartesian coordinates.

    Parameters
    ----------
    values: array
        Values of the axis to convert (Nx3)

    Returns
    -------
    ndarray of the axis (Nx3)
    """

    r = values[:, 0]
    phi = values[:, 1]
    if len(values.shape) > 2:
        z = values[:, 2]

    affixe = r * np.exp(1j * phi)
    x = np.real(affixe)
    y = np.imag(affixe)

    if len(values.shape) > 2:
        return np.column_stack((x, y, z))
    else:
        return np.column_stack((x, y))


def xyz_to_rphiz_field(values: np.ndarray, phi: np.ndarray):
    """Converts field values from cartesian coordinates into cylindrical coordinates.

    Parameters
    ----------
    values: array
        Values of the field to convert (Nx2 without axial component, or Nx3)
    phi: array
        Values of the angle axis (N)

    Returns
    -------
    ndarray of the field (Nx2 without axial component, or Nx3)
    """

    field_x = values[:, 0]
    field_y = values[:, 1]

    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)

    field_r = cos_phi * field_x + sin_phi * field_y
    field_phi = -sin_phi * field_x + cos_phi * field_y

    return np.column_stack((field_r, field_phi, values[:, 2:]))


def rphiz_to_xyz_field(values: np.ndarray, phi: np.ndarray):
    """Converts field values from cylindrical coordinates into cartesian coordinates.

    Parameters
    ----------
    values: array
        Values of the field to convert (Nx2 without axial component, or Nx3)
    phi: array
        Values of the angle axis (N)

    Returns
    -------
    ndarray of the field (Nx2 without axial component, or Nx3)
    """

    field_r = values[:, 0]
    field_phi = values[:, 1]

    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)

    field_x = cos_phi * field_r - sin_phi * field_phi
    field_y = sin_phi * field_r + cos_phi * field_phi

    return np.column_stack((field_x, field_y, values[:, 2:]))


def time_to_freqs(values, is_real):
    """Frequencies of the FFT of a signal, from its time vector."""
    is_time = True
    return comp_fft_freqs(values, is_time, is_real)


def freqs_to_time(values, is_real):
    """Time vector of a signal, from the frequencies of its FFT."""
    is_angle = False
    return comp_fft_time(values, is_angle, is_real)


def angle_to_wavenumber(values, is_real):
    """Wavenumbers of the FFT of a signal, from its angle vector."""
    is_time = False
    return comp_fft_freqs(values, is_time, is_real)


def wavenumber_to_angle(values, is_real):
    """Angle vector of a signal, from the wavenumbers of its FFT."""
    is_angle = True
    return comp_fft_time(values, is_angle, is_real)


def xy_to_rphi(x, y):
    """Polar coordinates (angle between 0 and 2*pi) of cartesian ones."""
    affixe = x + 1j * y
    r = np.abs(affixe)
    phi = (np.angle(affixe) + 2 * np.pi) % (2 * np.pi)

    return (r, phi)


def rphi_to_xy(r, phi):
    """Cartesian coordinates of polar ones."""
    affixe = r * np.exp(1j * phi)
    x = np.real(affixe)
    y = np.imag(affixe)

    return (x, y)


def cart2pol(field_x, field_y, phi):
    """Radial and tangential components of a field, from the cartesian ones."""
    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)

    dim_array = np.ones((1, field_x.ndim), int).ravel()
    dim_array[1] = -1

    # Reshape b with dim_array and perform elementwise multiplication with
    # broadcasting along the singleton dimensions for the final output
    cos_phi_reshaped = cos_phi.reshape(dim_array)
    sin_phi_reshaped = sin_phi.reshape(dim_array)

    field_r = field_x * cos_phi_reshaped + field_y * sin_phi_reshaped
    field_phi = -field_x * sin_phi_reshaped + field_y * cos_phi_reshaped

    return (field_r, field_phi)


def pol2cart(field_r, field_phi, phi):
    """Cartesian components of a field, from the radial and tangential ones."""
    cos_phi = np.cos(phi)
    sin_phi = np.sin(phi)

    dim_array = np.ones((1, field_r.ndim), int).ravel()
    if len(dim_array) > 1:
        dim_array[1] = -1

        # Reshape b with dim_array and perform elementwise multiplication with
        # broadcasting along the singleton dimensions for the final output
        cos_phi_reshaped = cos_phi.reshape(dim_array)
        sin_phi_reshaped = sin_phi.reshape(dim_array)
    else:
        cos_phi_reshaped = cos_phi
        sin_phi_reshaped = sin_phi

    field_x = field_r * cos_phi_reshaped - field_phi * sin_phi_reshaped
    field_y = field_r * sin_phi_reshaped + field_phi * cos_phi_reshaped

    return (field_x, field_y)


def rphiz_to_xyz_3d(values: np.ndarray):
    """Converts axis values from cylindrical coordinates into cartesian coordinates.

    Parameters
    ----------
    values: array
        Values of the axis to convert (Nx3)

    Returns
    -------
    ndarray of the axis (Nx3)
    """

    r = values[:, 0]
    phi = values[:, 1]
    z = values[:, 2]

    affixe = r * np.exp(1j * phi)
    x = np.real(affixe)
    y = np.imag(affixe)

    return np.column_stack((x, y, z))


def cart2pol_points(values: np.ndarray, points):
    """Converts field values from cartesian coordinates into cylindrical coordinates.

    Parameters
    ----------
    values: array
        Values of the field to convert (Nx3)
    points: array
        Coordinates of the points (Nx3)

    Returns
    -------
    ndarray of the field (Nx3)
    """

    phi = xyz_to_rphiz(points)[:, 1]
    return xyz_to_rphiz_field(values, phi)


def pol2cart_points(values: np.ndarray, points):
    """Converts field values from cylindrical coordinates into cartesian coordinates.

    Parameters
    ----------
    values: array
        Values of the field to convert (Nx3)
    points: array
        Coordinates of the points (Nx3)

    Returns
    -------
    ndarray of the field (Nx3)
    """

    phi = xyz_to_rphiz(points)[:, 1]
    return rphiz_to_xyz_field(values, phi)
