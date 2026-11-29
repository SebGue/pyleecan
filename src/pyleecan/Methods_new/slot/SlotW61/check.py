from ..Slot import SlotCheckError
from . import S61_InnerCheckError, S61_W21CheckError, S61_WindHError, S61_WindWError
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def check(self, lam: Lamination | Notch | None = None) -> None:
    """Check that the SlotW61 object is correct

    Parameters
    ----------
    self : SlotW61
        A SlotW61 object
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (default: the parent)

    Returns
    -------
    None
    Raises
    -------
    S61_InnerCheckError
       Slot 61 is for inner lamination only
    S61_W21CheckError
        You must have W2 < W1
    S61_WindHError
        You must have W3+W4 < H2
    S61_WindWError
        You must have W3 < (W1-W2)/2
    """

    if self.is_outwards(lam=lam):
        raise S61_InnerCheckError("Slot 61 is for inner lamination only")

    if self.W1 <= self.W2:
        raise S61_W21CheckError("You must have W2 < W1")

    if self.H3 + self.H4 >= self.H2:
        raise S61_WindHError("You must have W3+W4 < H2")

    if self.W3 >= (self.W1 - self.W2) / 2:
        raise S61_WindWError("You must have W3 < (W1-W2)/2")
