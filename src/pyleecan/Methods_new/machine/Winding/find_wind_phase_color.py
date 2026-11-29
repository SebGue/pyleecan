from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from ....Classes_pydantic.machine.lamination import Lamination


def find_wind_phase_color(
    self, label: str, wind_mat: np.ndarray | None = None, lam: Lamination | None = None
) -> tuple[str | list, str | None]:
    """Returns Color phase of the Winding surface

    Parameters
    ----------
    self : Winding
        A Winding object
    label : str
        the label of the surface
    wind_mat : numpy.ndarray
        A matrix [Nrad,Ntan,Zs,qs] representing the winding
        (default: self.get_connection_mat())
    lam : Lamination, optional
        Lamination holding the winding (default: the parent)

    Returns
    -------
    color: str
        Color of the zone
    sign: str
        "+" or "-" (None without phase)
    """
    if wind_mat is None:
        wind_mat = self.get_connection_mat(lam=lam)
    return self._find_wind_phase_color(label, wind_mat)
