"""Machine.check: machines of the library, rules of the laminations, slots, conductors"""

from glob import glob
from os.path import basename, join

import pytest

from pyleecan import load
from pyleecan.definitions import DATA_DIR
from pyleecan.errors import (
    C12_WireDontFit,
    LC_VentYokeOut,
    M1C_RingTooLarge,
    S28_ZsCheckError,
    SlotCheckError,
    SLSRPMOutterError,
    SquirrelCageCheckError,
)
from pyleecan.machine import CondType12, LamHole, LamSlot
from pyleecan.slot import SlotW28, SlotWLSRPM, VentilationCirc

MACHINES = [basename(path)[:-5] for path in glob(join(DATA_DIR, "machine", "*.json"))]
REFUSED = {
    # Wins_cond: diameter of one wire
    "BMW_i3": C12_WireDontFit,
    "TESLA_S": C12_WireDontFit,
    "Stellantis_IPMSM_test": C12_WireDontFit,
    "Stellantis_IPMSM_test_doubleV": C12_WireDontFit,
    # Ring larger than the bore of the stator
    "SCIM_006": M1C_RingTooLarge,
    "SCIM_L2EP_48s_2p": M1C_RingTooLarge,
    # Cage with p=3, 4 poles (p=2 in the stator)
    "LSPM_001": SquirrelCageCheckError,
    # Magnets which touch
    "SPMSM_LamSlotMultiWind": SlotCheckError,
}


def load_machine(name):
    return load(join(DATA_DIR, "machine", name + ".json"))


@pytest.mark.parametrize("name", sorted(MACHINES))
def test_library(name):
    """Machines of the library: valid, or known to be refused"""
    machine = load_machine(name)
    if name in REFUSED:
        with pytest.raises(REFUSED[name]):
            machine.check()
    else:
        machine.check()


def test_slot_lsrpm():
    """The slot is drawn outwards (the check was inverted)"""
    lam = LamSlot(is_internal=False, Rint=0.0507, Rext=0.0725, slot=SlotWLSRPM())
    lam.slot.check(lam=lam)
    with pytest.raises(SLSRPMOutterError, match="inner lamination"):
        lam = LamSlot(is_internal=True, Rint=0.01, Rext=0.05, slot=SlotWLSRPM())
        lam.slot.check(lam=lam)


def test_slot_w28_tolerance():
    """The slots can fill the pitch, 0.1 % of tolerance"""
    lam = load_machine("SCIM_010").stator
    lam.slot.check(lam=lam)
    assert isinstance(lam.slot, SlotW28)
    lam.slot.W3 *= 1.005
    with pytest.raises(S28_ZsCheckError):
        lam.slot.check(lam=lam)


def test_ventilation_between_holes():
    """Between the radius of a lamination with holes, in the yoke of the others"""
    machine = load_machine("Jaguar_I_Pace")
    rotor = machine.rotor
    assert isinstance(rotor, LamHole)
    rotor.check()
    out = VentilationCirc(Zh=8, D0=10e-3, H0=rotor.Rext)
    rotor.axial_vent = [out]
    with pytest.raises(LC_VentYokeOut):
        rotor.check()

    rotor = load_machine("SCIM_5kw_Zaheer").rotor  # Slots
    Ryoke = rotor.Rint + rotor.comp_height_yoke()
    rotor.axial_vent = [VentilationCirc(Zh=8, D0=1e-3, H0=Ryoke)]
    with pytest.raises(LC_VentYokeOut):
        rotor.check()


def test_cond_type12():
    """Diameter not given: nothing to check; same diameter as the wire: valid"""
    CondType12(Nwppc=7, Wwire=2e-4, Wins_wire=None, Wins_cond=None).check()
    CondType12(Nwppc=1, Wwire=1.1035756e-3, Wins_wire=1e-6, Wins_cond=None).check()
    CondType12(Nwppc=1, Wwire=1e-3, Wins_wire=1e-6, Wins_cond=1.002e-3).check()
    with pytest.raises(C12_WireDontFit):
        CondType12(Nwppc=1, Wwire=1e-3, Wins_wire=1e-6, Wins_cond=1.001e-3).check()
    with pytest.raises(C12_WireDontFit):
        CondType12(Nwppc=7, Wwire=1e-3, Wins_wire=0, Wins_cond=1e-3).check()


def test_lam_squirrel_cage_mag():
    """One hole is enough (was an assertion)"""
    rotor = load_machine("LSPM_001").rotor
    assert len(rotor.hole) == 1
    rotor.winding.p = 2
    rotor.check()
    rotor.hole[0].Zh += 2
    with pytest.raises(SquirrelCageCheckError, match="same value for p"):
        rotor.check()
    rotor.hole = []
    with pytest.raises(SquirrelCageCheckError, match="must have a hole"):
        rotor.check()
