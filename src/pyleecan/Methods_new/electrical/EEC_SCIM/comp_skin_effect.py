from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ....Classes_pydantic.machine.machine import Machine


def comp_skin_effect(self, machine: Machine | None = None) -> None:
    """Compute and set the skin effect factors (update value in object)

    Parameters
    ----------
    self : EEC_SCIM
        An EEC_SCIM objects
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
    CondR = machine.rotor.winding.conductor
    felec = self.OP.get_felec()
    slip = self.OP.get_slip()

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

    # compute skin_effect on rotor side
    if felec * slip != 0:
        self.Xkr_skinR = CondR.comp_skin_effect_resistance(
            freq=felec * slip, T_op=self.Trot, T_ref=20,
            winding=machine.rotor.winding,
            lam=machine.rotor,
        )

        self.Xke_skinR = CondR.comp_skin_effect_inductance(
            freq=felec * slip, T_op=self.Trot, T_ref=20,
            winding=machine.rotor.winding,
            lam=machine.rotor,
        )
    else:
        self.Xkr_skinR, self.Xke_skinR = 1, 1
