"""Functions of the data: FFT, conversions, derivation and integration, dqh transformation, parsing."""

axes_dict = {
    "angle": ["wavenumber", "ifft", "rad"],
    "time": ["freqs", "ifft", "s"],
    "xyz": ["rphiz", "pol2cart", "m"],
}
"""{axis: [transformed axis, transformation, unit]}"""
axes_dict_transformation = axes_dict
"""Same as axes_dict (old name)"""

rev_axes_dict = {
    "wavenumber": ["angle", "fft", "dimless"],
    "freqs": ["time", "fft", "Hz"],
    "rphiz": ["xyz", "cart2pol", "m"],
}
"""{transformed axis: [axis, transformation, unit]}"""
