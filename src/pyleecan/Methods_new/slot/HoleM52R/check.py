import numpy as np

from ..Slot import SlotCheckError
from . import S52R_H12CheckError, S52R_NoneError, S52R_R0CheckError, S52R_widthCheckError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination


def check(self, lam: Lamination | None = None) -> None:
    """Check that the HoleM52 object is correct

    Parameters
    ----------
    self : HoleM52R
        A HoleM52R object
    lam : Lamination, optional
        Lamination holding the hole (default: the parent)

    Returns
    -------
    None

    Raises
    -------
    S52R_H12CheckError
        You must have H2 < H1
    S52R_alphaCheckError
        The teeth are too wide for the lamination (reduce W3 or H0)
    S52R_W1CheckError
        W1 is <=0, you must reduce W0 or W3
    """

    # Check that everything is set
    if self.W0 is None:
        raise S52R_NoneError("You must set W0 !")
    elif self.W1 is None:
        raise S52R_NoneError("You must set W1 !")
    elif self.H0 is None:
        raise S52R_NoneError("You must set H0 !")
    elif self.H1 is None:
        raise S52R_NoneError("You must set H1 !")
    elif self.H2 is None:
        raise S52R_NoneError("You must set H2 !")
    elif self.R0 is None:
        raise S52R_NoneError("You must set R0 !")

    if self.H2 >= self.H1:
        raise S52R_H12CheckError("You must have H2 < H1")

    if self.R0 >= self.H1:
        raise S52R_R0CheckError("You must have R0 < H1")

    if self.R0 >= self.H1 - self.H2:
        raise S52R_R0CheckError("You must have R0 < H1")

    h = self.H1 - self.H2
    w = self.W0 + self.W1
    Z2 = np.sqrt((self.get_Rext(lam=lam) - self.H0) ** 2 - h**2) - h + 1j * w / 2

    if np.angle(Z2) >= np.pi / self.Zh:
        raise S52R_widthCheckError(
            "The hole is too wide for the lamination (reduce W1, H0 or W0)"
        )
