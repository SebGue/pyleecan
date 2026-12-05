from os.path import join

from pyleecan import load_material
from pyleecan.machine.cond_type21 import CondType21
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.lam_squirrel_cage_mag import LamSquirrelCageMag
from pyleecan.machine.machine_lspm import MachineLSPM
from pyleecan.slot.slot_w10 import SlotW10
from pyleecan.machine.winding import Winding
from pyleecan.machine.winding_sc import WindingSC
from pyleecan.slot.hole_m52 import HoleM52
from pyleecan.slot.slot_w21 import SlotW21
from pyleecan.machine.shaft import Shaft
from pyleecan.definitions import DATA_DIR


def test_plot_LSPM(tmp_path):
    """Define and Plot the LSPM machine."""
    LSPM = MachineLSPM(name="LSPM_001")

    Copper1 = load_material("Copper1")
    M400_50A = load_material("M400-50A")
    MagnetPrius = load_material("MagnetPrius")

    mm = 1e-3  # Millimeter

    # Stator Lamination setup
    stator = LamSlotWind(
        Rint=132.5 * mm,  # internal radius [m]
        Rext=200 * mm,  # external radius [m]
        L1=350
        * mm,  # Lamination stack active length [m] without radial ventilation airducts
        # but including insulation layers between lamination sheets
        Nrvd=0,  # Number of radial air ventilation duct
        Kf1=0.95,  # Lamination stacking / packing factor
        is_internal=False,
        is_stator=True,
    )

    # Stator Slot setup
    stator.slot = SlotW10(
        Zs=48,  # Slot number
        H0=1.0 * mm,  # Slot isthmus height
        H1=1 * mm,  # Height
        H2=30 * mm,  # Slot height below wedge
        W0=12 * mm,  # Slot isthmus width
        W1=14 * mm,  # Slot top width
        W2=12 * mm,  # Slot bottom width
    )

    # rotor winding setup
    stator.winding = Winding(
        qs=3,  # number of phases
        Lewout=0,  # staight length of conductor outside lamination before EW-bend
        p=2,  # number of pole pairs
        Ntcoil=9,  # number of turns per coil
        Npcp=1,  # number of parallel circuits per phase
        Nslot_shift_wind=0,
        is_reverse_wind=False,
    )

    # rotor Lamination setup
    rotor = LamSquirrelCageMag(
        Rint=45 * mm,
        Rext=131 * mm,
        is_internal=True,
        is_stator=False,
        L1=stator.L1,
        Hscr=20 * mm,
        Lscr=15 * mm,
        ring_mat=Copper1,
    )

    # rotor magnets setup
    rotor.hole = list()
    rotor.hole.append(
        HoleM52(Zh=4, W0=60 * mm, H0=25 * mm, H1=20 * mm, H2=0 * mm, W3=15 * mm)
    )
    rotor.hole[0].magnet_0.mat_type = MagnetPrius
    rotor.hole[0].magnet_0.type_magnetization = 1

    # rotor slot Setup
    rotor.slot = SlotW21(
        Zs=28,  # Slot number
        H0=3.0 * mm,  # Slot isthmus height
        H1=0 * mm,
        H2=15 * mm,  # Slot height below wedge
        W0=3 * mm,  # Slot isthmus width
        W1=13 * mm,
        W2=10 * mm,  # Slot bottom width
    )

    # squirrel cage Setup
    rotor.winding = WindingSC(
        is_reverse_wind=False,
        Nslot_shift_wind=0,
        qs=14,
        Ntcoil=1,
        Npcp=1,
        type_connection=0,
        p=2,
        Lewout=17 * mm,
    )

    # Squirrel Cage Conductor bars Setup
    rotor.winding.conductor = CondType21(
        Hbar=20 * mm,
        Wbar=10 * mm,
        Wins=0,
    )
    # material setup
    stator.mat_type = M400_50A  # Stator Lamination material
    rotor.mat_type = M400_50A  # Rotor Lamination material
    stator.winding.conductor.cond_mat = Copper1  # Stator winding conductor material

    LSPM.stator = stator
    LSPM.rotor = rotor
    LSPM.shaft = Shaft(Drsh=rotor.Rint * 2)
    # LSPM.save(library_path("machine", "LSPM_001"))
    LSPM.plot(is_show_fig=False, save_path=join(tmp_path, "test_LSPM.png"))


def test_rotor_surfaces_of_every_hole():
    """Each set of holes adds its surfaces to the rotor (only the last one did), which builds without hole."""
    from pyleecan import load_machine

    machine = load_machine("LSPM_001")
    rotor = machine.rotor
    holes = rotor.hole
    counts = []
    for hole_list in ([], holes, holes + [h.model_copy(deep=True) for h in holes]):
        rotor.hole = hole_list
        counts.append(len(rotor.build_geometry(sym=1, machine=machine)))
    assert counts[2] - counts[1] == counts[1] - counts[0] > 0
