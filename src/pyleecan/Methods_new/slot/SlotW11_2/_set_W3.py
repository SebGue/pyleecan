from ....classes_common.check import check_var
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination
    from ....Classes_pydantic.machine.notch import Notch


def _set_W3(self, value: float, lam: Lamination | Notch | None = None) -> None:
    """setter of W3

    Parameters
    ----------
    self : SlotW11_2
        A SlotW11_2 object
    value : float
        value of W3
    lam : Lamination or Notch, optional
        Lamination (or notch) holding the slot (None on an assignment)
    """

    check_var("W3", value, "float", Vmin=0)
    previous = self.W3
    self.W3 = value

    # Compute W1 and W2 to match W3 tooth constraint, with the lamination
    # given. On an assignment (no lamination: no parent links), a changed W3
    # clears W1 and W2, recomputed from W3 by the next method given the
    # lamination (as for a slot built without them)
    if lam is not None:
        try:
            self._comp_W(lam=lam)
        except Exception:
            pass
    elif self.is_cstt_tooth and previous is not None and previous != value:
        self.W1 = None
        self.W2 = None
