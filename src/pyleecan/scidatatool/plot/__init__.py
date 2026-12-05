"""Plots of the data (1D to 4D, GIF animations) and the figures of pyleecan."""

unit_dict = {
    "time": "s",
    "angle": "°",
    "freqs": "Hz",
    "wavenumber": "",
    "phase": "",
    "z": "m",
    "radius": "m",
    "distance": "m",
    "loadcases": "",
    "eccentricity": "%",
    "frequency": "Hz",
    "revolution": "",
    "order": "",
    "Critical band rate": "Bark",
    "speed": "rpm",
    "Rotation speed": "rpm",
    "modes": "",
    "designs": "",
}
"""{axis: unit shown in the labels}"""

axis_norm_dict = {
    "time": ["angle_rotor", "speed"],
    "angle": ["tooth_id", "distance"],
    "freqs": ["elec_order", "mech_order"],
    "wavenumber": ["space_order"],
    "z": ["x L"],
    "Critical band rate": ["Hz"],
}
"""{axis: normalizations shown in the menus of the plots}"""

norm_name_dict = {
    "elec_order": "Electrical order",
    "mech_order": "Mechanical order",
    "space_order": "Space order",
    "distance": "Distance",
    "angle_rotor": "Rotor mechanical angle",
    "tooth_id": "Stator tooth number",
    "x L": "x L",
    "Hz": "Hz",
    "speed": "speed",
}
"""{normalization: name in the labels}"""

norm_dict = {
    "elec_order": "Electrical order []",
    "mech_order": "Mechanical order []",
    "space_order": "Space order []",
    "distance": "Distance [m]",
    "angle_rotor": "Rotor mechanical angle [°]",
    "tooth_id": "Stator tooth number []",
    "Hz": "Frequency [Hz]",
    "Bark": "Critical band rate [Bark]",
    "time": "Time [s]",
    "speed": "Rotation speed [rpm]",
}
"""{normalization: name and unit in the labels}"""

axes_dict = {
    "freqs": "frequency",
    "cr_band": "critical band rate",
    "z": "axial direction",
    "loadcases": "load cases",
}
"""{axis: name in the labels}"""

fft_dict = {
    "time": "freqs",
    "angle": "wavenumber",
}
"""{axis: axis of its Fourier transform}"""

ifft_dict = {
    "freqs": "time",
    "wavenumber": "angle",
}
"""{axis: axis of its inverse Fourier transform}"""

# Colors and linestyles
COLORS = [
    "tab:blue",
    "tab:orange",
    "tab:green",
    "tab:red",
    "tab:purple",
    "tab:brown",
    "tab:pink",
    "tab:gray",
    "tab:olive",
    "tab:cyan",
    "b",
    "g",
    "m",
    "yellow",
    "black",
    "lawngreen",
    "dodgerblue",
    "darkviolet",
    "deeppink",
]
"""Colors of the curves of the 2D plots, in this order"""

LINESTYLES = [
    "solid",
    "dotted",
    "dashed",
    "dashdot",
    (0, (1, 10)),
    (0, (5, 10)),
    (0, (3, 5, 1, 5)),
    (0, (3, 10, 1, 10)),
    (0, (3, 5, 1, 5, 1, 5)),
    (0, (3, 1, 1, 1, 1, 1)),
]
"""Line styles of the curves of the 2D plots, in this order"""

REV_COMP_DICT = {
    "radial": "radial",
    "tangential": "circumferential",
    "axial": "axial",
    "comp_x": "x-axis component",
    "comp_y": "y-axis component",
    "comp_z": "z-axis component",
}
"""{component of a vector field: its name in the titles}"""

PARAM_3D = [
    "is_2D_view",
    "is_contour",
    "is_same_size",
    "N_stem",
    "colormap",
    "annotation_delim",
    "marker_color",
    "z_range",
]
"""Arguments of the 3D plots (taken from the arguments of plot_2D_Data and plot_3D_Data)"""

PARAM_2D = [
    "color_list",
    "data_list",
    "legend_list",
    "fund_harm_dict",
    "is_show_legend",
]
"""Arguments of the 2D plots (taken from the arguments of plot_2D_Data)"""
