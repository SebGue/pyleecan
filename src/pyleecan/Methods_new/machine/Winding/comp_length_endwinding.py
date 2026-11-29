from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.lamination import Lamination


def comp_length_endwinding(self, lam: Lamination | None = None) -> float:
    """Compute the Winding overhang length on one side for a half-turn[m]

    Parameters
    ----------
    self: Winding
        A Winding object
    lam : Lamination, optional
        Lamination holding the winding (default: the parent of the winding)

    Returns
    -------
    Lewout : float
        End-winding length on one side for a half-turn [m].
    """

    if self.end_winding is None:
        return self.Lewout
    else:
        return self.Lewout + self.end_winding.comp_length(winding=self, lam=lam)
