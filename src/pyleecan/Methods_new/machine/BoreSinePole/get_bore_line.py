from ....classes_common.parents import container_or_parent
from ....classes_common.logger_context import get_logger
from ....Classes_pydantic.geometry.segment import Segment
from ....classes_common.errors import ParentMissingError
import numpy as np
from scipy.optimize import fmin
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.bore_sine_pole import BoreSinePole
    from ....Classes_pydantic.machine.lamination import Lamination

NN = 30  # number of segments per half pole


def get_bore_line(self, prop_dict: dict | None = None, lam: Lamination | None = None) -> list:
    """Return the bore line description
    adapted sine field pole geometry from the text book:
    "Müller, Germar, et al. Berechnung Elektrischer Maschinen. Hoboken, NJ, United States, Wiley, 2008."
    ("Calculation of electric machines")

    Parameters
    ----------
    self : BoreSinePole
        A BoreSinePole object
    prop_dict : dict
        Property dictionary to apply on the lines
    lam : Lamination, optional
        Lamination holding the bore (default: the parent)

    Returns
    -------
    bore_list : list
        List of bore lines
    """
    lam = container_or_parent(self, lam, "lam")

    if lam is not None:
        Rbo = lam.get_Rbo()
    else:
        raise ParentMissingError("Error: The slot is not inside a Lamination")

    logger = get_logger(self)

    # Compute the shape
    alpha1 = np.pi / self.N  # Half bore pitch [rad]

    # Checking max width and W0
    w_max = _get_pole_width_max(self, lam=lam)  # [m]
    if self.W0 is not None and self.W0 < w_max:
        w_max = self.W0
    elif self.W0 is not None and self.W0 > w_max:
        logger.warning("Enforcing permissible pole width (W0).")

    phi_max = _get_phi(self, w_max, lam=lam)
    phi = np.linspace(-phi_max, phi_max, 2 * NN + 1)

    Zedge = self.get_pole_shape(-phi_max, lam=lam)
    xedge = (Zedge * np.exp(1j * alpha1)).real
    Rq = Rbo + self.delta_d - self.delta_q

    # Create the first pole bore line
    Z = [self.get_pole_shape(p, lam=lam) for p in phi]

    if self.delta_q is not None and Rq < xedge:
        line = Segment(begin=Zedge * np.exp(1j * alpha1), end=1j * Zedge.imag * np.exp(1j * alpha1))
        inter = line.intersect_line(Rq, Rq + 1j * Rq)
        if len(inter) != 1:
            raise ValueError(f"BoreSinePole: {len(inter)} q axis intersections, 1 expected")

        if inter[0].imag <= 0:
            inter = line.intersect_line(0, Rq)
            if len(inter) != 1:
                raise ValueError(f"BoreSinePole: {len(inter)} q axis intersections, 1 expected")

            logger.warning("Enforcing permissible q axis air gap (delta_q).")
            Z.insert(0, inter[0] * np.exp(-1j * alpha1))
            Z.append(Z[0].conjugate())

        else:
            Z.insert(0, inter[0] * np.exp(-1j * alpha1))
            Z.append(Z[0].conjugate())
            Z.insert(0, Rq * np.exp(-1j * alpha1))
            Z.append(Z[0].conjugate())

    else:
        Z.append(xedge * np.exp(1j * alpha1))
        Z.insert(0, Z[-1].conjugate())

    # Create the lines
    bore_list = list()
    for ii in range(self.N):
        for jj in range(len(Z) - 1):
            bore_list.append(
                Segment(
                    begin=Z[jj] * np.exp(1j * (2 * alpha1 * (ii - 1 / 2) + self.alpha)),
                    end=Z[jj + 1] * np.exp(1j * (2 * alpha1 * (ii - 1 / 2) + self.alpha)),
                    prop_dict=prop_dict,
                )
            )

    return bore_list


def _get_phi_max(obj, lam=None):
    """ "Internal method to get max. pole angle."""
    phi_max = fmin(lambda x: -obj.get_pole_shape(x, lam=lam).imag, 0, disp=False)[0]
    return min(np.pi / 2, phi_max)


def _get_pole_width_max(obj: BoreSinePole, lam: Lamination | None = None) -> float:
    """Return the max. pole width and the angle of the max. pole width

    Parameters
    ----------
    obj : BoreSinePole
        a BoreSinePole object

    Returns
    -------
    w_max : float
        max. pole width [m]
    """
    phi_max = _get_phi_max(obj, lam=lam)
    w_max = 2 * obj.get_pole_shape(phi_max, lam=lam).imag

    return w_max


def _get_phi(obj: BoreSinePole, w, lam: Lamination | None = None) -> float:
    """Return the angle of the pole width

    Parameters
    ----------
    obj : BoreSinePole
        a BoreSinePole object

    Returns
    -------
    phi : float
        angle of the pole width [rad]
    """
    phi_max = _get_phi_max(obj, lam=lam)
    phi = fmin(
        lambda x: abs(obj.get_pole_shape(x, lam=lam).imag - w / 2) + max(x - phi_max, 0),
        0,
        disp=False,
    )[0]
    return phi
