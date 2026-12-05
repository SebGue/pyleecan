"""Names of the phases."""

import string


def gen_name(N: int, is_add_phase: bool = False) -> list:
    """Generate a list of phase name.

    Parameters
    ----------
    N : int
        number of name the generate
    is_add_phase : bool
        True to add "Phase " in the resulting names

    Returns
    -------
    Name_list: list
        A list of phase name

    """

    Alpha = string.ascii_uppercase

    Name_list = []
    for i in range(N):
        if is_add_phase:
            name = "Phase "
        else:
            name = ""
        if i // 26 > 0:
            name += Alpha[(i // 26) - 1]
        name += Alpha[i % 26]
        Name_list.append(name)

    return Name_list
