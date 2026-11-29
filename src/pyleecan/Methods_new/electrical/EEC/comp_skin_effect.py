from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_skin_effect(self, machine: Machine | None = None) -> None:
    """Compute the skin effect factors (update value in object)

    Parameters
    ----------
    self : EEC
        An EEC objects
    machine : Machine, optional
        Machine of the equivalent circuit (default: the machine of the
        simulation holding it)

    """

    assert self.OP is not None
    assert self.Tsta is not None
    assert self.Trot is not None
    if machine is None:
        machine = self.get_machine_from_parent()
    CondS = machine.stator.winding.conductor
    felec = self.OP.get_felec()

    # compute skin_effect on stator side
    self.Xkr_skinS = CondS.comp_skin_effect_resistance(
        freq=felec, T_op=self.Tsta, T_ref=20,
        winding=machine.stator.winding,
        lam=machine.stator,
    )

    self.Xke_skinS = CondS.comp_skin_effect_inductance(
        freq=felec, T_op=self.Tsta, T_ref=20,
        winding=machine.stator.winding,
        lam=machine.stator,
    )
