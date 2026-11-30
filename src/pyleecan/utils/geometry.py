# -*- coding: utf-8 -*-

from numpy import arctan, exp, sqrt, tan


def comp_flower_arc(alpha, Rarc, Rext):
    """Compute the angle and end of a "flower arc".

    Parameters
    ----------
    alpha : float
        Angular width of the arc (angle(z_top_feft)=alpha/2)
    Rarc : float
        The radius of the arc to draw [m]
    Rext : float
        The radius of the external arc ((Rext,0) is on the
        flower arc) [m]

    Returns
    -------
    (alpha_lim,z_top_left,z_top_right) : (float, complex, complex)
        alpha_lim: angle of the arc [ard]
        z_top_left: first point of the arc
        z_top_right: second point fo the arc

    """
    # For readibility
    R = Rarc
    T = tan(alpha / 2)

    # Computation of the angle of the Arc (analitical solution for
    # equation : tan(alpha_mag/2) = Rsin(alpha)/(Rext-R(1-cos(alpha))
    alpha_lim1 = -2 * arctan(
        (R + sqrt(R**2 + 2 * R * Rext * T**2 - Rext**2 * T**2)) / (T * (2 * (R - Rext)))
    )
    alpha_lim2 = -2 * arctan(
        (R - sqrt(R**2 + 2 * R * Rext * T**2 - Rext**2 * T**2)) / (T * (2 * R - Rext))
    )
    alpha_lim = min(abs(alpha_lim1), abs(alpha_lim2))

    z_top_left = R * exp(+1j * alpha_lim) + (Rext - R)
    z_top_right = R * exp(-1j * alpha_lim) + (Rext - R)

    return (alpha_lim, z_top_left, z_top_right)
# -*- coding: utf-8 -*-

from numpy import array


def comp_surface_num(point_list):
    """Compute the surface of the Polygon defined by the points

    Parameters
    ----------
    point_list : list
        List of complex coordinate of the points

    Returns
    -------
    S: float
        Surface of the closed surface [m**2]

    """

    # We have to be sure that the surface is closed
    # (ie point_list[0]=point_list[end]) If it's already the case Xi+1 - Xi =0
    point_list.append(point_list[0])

    point_array = array(point_list)

    # We translate the points so every point have imag >=0
    min_imag = min(point_array.imag)
    if min_imag < 0:
        point_array += abs(min_imag) * 1j

    S_acc = 0
    for ii in range(point_array.size - 1):
        Var_X = point_array[ii + 1].real - point_array[ii].real
        Var_Y = point_array[ii + 1].imag + point_array[ii].imag

        S_acc += Var_Y * Var_X

    return abs(S_acc / 2.0)
from numpy import exp, angle, pi


def cut_lines_between_angles(line_list, begin_angle, end_angle):
    """Cut a list of lines between two angles
    Assume that the lines draw a closed surface centered on O
    Constraint: end_angle - begin_angle < pi (first cut remove half the lines)

    Parameters
    ----------
    line_list : [Line]
        list of line to cut
    begin_angle : float
        Begin angle of the cut [rad]
    end_angle : float
        End angle of the cut [rad]

    Returns
    -------
    cut_lines : [Line]
        Cut lines between the two angles
    """

    first_cut = list()
    cut_lines = list()
    # First cut
    for line in line_list:
        top_split_list, _ = line.split_line(0, exp(1j * begin_angle))
        first_cut.extend(top_split_list)
    # Second cut
    for line in first_cut:
        _, bot_split_list = line.split_line(0, exp(1j * end_angle))
        cut_lines.extend(bot_split_list)

    # Check that lines are in the correct way
    if (angle(cut_lines[0].get_begin()) % (2 * pi)) - (begin_angle % (2 * pi)) > 1e-6:
        cut_lines = cut_lines[::-1]

    return cut_lines
