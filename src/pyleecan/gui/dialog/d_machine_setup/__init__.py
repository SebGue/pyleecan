"""Machine setup dialog (``DMachineSetup``): its steps, by machine type, and their pages."""

from typing import Any

from pyleecan.gui.dialog.d_machine_setup.s_bar.s_bar import SBar
from pyleecan.gui.dialog.d_machine_setup.s_lam_shape.s_lam_shape import SLamShape
from pyleecan.gui.dialog.d_machine_setup.s_machine_dimension.s_machine_dimension import (
    SMachineDimension,
)
from pyleecan.gui.dialog.d_machine_setup.s_machine_type.s_machine_type import (
    SMachineType,
)
from pyleecan.gui.dialog.d_machine_setup.s_skew.s_skew import SSkew
from pyleecan.gui.dialog.d_machine_setup.s_wind_cond.s_wind_cond import SWindCond
from pyleecan.gui.dialog.d_machine_setup.s_winding.s_winding import SWinding
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.hole_page import (
    empty_hole,
    empty_magnet,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.p_hole_m50.p_hole_m50 import (
    PHoleM50,
)
from pyleecan.gui.dialog.d_machine_setup.sm_hole_mag.sm_hole_mag import SMHoleMag
from pyleecan.gui.dialog.d_machine_setup.sm_slot.sm_slot import SMSlot
from pyleecan.gui.dialog.d_machine_setup.sw_pole.sw_pole import SWPole
from pyleecan.gui.dialog.d_machine_setup.sw_slot.sw_slot import SWSlot
from pyleecan.gui.resources import pixmap_dict
from pyleecan.gui.utils.draft import empty_all
from pyleecan.machine.lam_hole import LamHole
from pyleecan.machine.lam_slot import LamSlot
from pyleecan.machine.lam_slot_mag import LamSlotMag
from pyleecan.machine.lam_slot_wind import LamSlotWind
from pyleecan.machine.lam_squirrel_cage import LamSquirrelCage
from pyleecan.machine.lam_squirrel_cage_mag import LamSquirrelCageMag
from pyleecan.machine.machine_dfim import MachineDFIM
from pyleecan.machine.machine_ipmsm import MachineIPMSM
from pyleecan.machine.machine_lspm import MachineLSPM
from pyleecan.machine.machine_scim import MachineSCIM
from pyleecan.machine.machine_sipmsm import MachineSIPMSM
from pyleecan.machine.machine_srm import MachineSRM
from pyleecan.machine.machine_syrm import MachineSyRM
from pyleecan.machine.machine_wrsm import MachineWRSM
from pyleecan.machine.winding import Winding
from pyleecan.machine.winding_sc import WindingSC
from pyleecan.slot.hole_m50 import HoleM50
from pyleecan.slot.slot_m10 import SlotM10

# Steps needed to setup a LamSlotWind
LSW_step = [SWSlot, SLamShape, SWinding, SWindCond]
"""Steps to set a LamSlotWind"""
# Steps needed to setup a LamSlotWind for the rotor of a WRSM
LP_step = [SWPole, SLamShape, SWinding, SWindCond, SSkew]
"""Steps to set a LamSlotWind with poles (rotor of a WRSM)"""
# Steps needed to setup a LamSquirrelCage
LSC_step = [SWSlot, SBar, SLamShape, SSkew]
"""Steps to set a LamSquirrelCage"""
# Steps needed to setup a LamSquirrelCageMag
LSCM_step = [SWSlot, SBar, SMHoleMag, SLamShape, SSkew]
"""Steps to set a LamSquirrelCageMag"""
# Steps needed to setup a LamHole
LH_step = [SMHoleMag, SLamShape, SSkew]
"""Steps to set a LamHole"""
# Steps needed to setup a LamSlot
LS_step = [SWSlot, SLamShape, SSkew]
"""Steps to set a LamSlot"""
# Steps needed to setup a LamSlotMag
LSM_step = [SMSlot, SLamShape, SSkew]
"""Steps to set a LamSlotMag"""
# Steps to start the design of a machine with 2 laminations
S_step = [SMachineType, SMachineDimension]
"""Steps to start the design of a machine with 2 laminations"""

# Defaut machine for initialization
machine1 = MachineSCIM(frame=None, shaft=None)
"""Default SCIM of the GUI"""
machine1.stator = LamSlotWind()
machine1.stator.winding = Winding()
machine1.rotor = LamSquirrelCage()
machine1.rotor.winding = WindingSC()
empty_all(machine1)  # Empty machine
machine1.type_machine = 1
machine1.stator.is_stator = True
machine1.rotor.is_stator = False
# Making sure that the winding parameter are defined as the user does have access to them in the GUI
machine1.rotor.winding.Ntcoil = 1
machine1.rotor.winding.Nlayer = 1
machine1.rotor.winding.coil_pitch = 0

machine4 = MachineDFIM(frame=None, shaft=None)
"""Default DFIM of the GUI"""
machine4.stator = LamSlotWind()
machine4.stator.winding = Winding()
machine4.rotor = LamSlotWind()
machine4.rotor.winding = Winding()
empty_all(machine4)  # Empty machine
machine4.type_machine = 4
machine4.stator.is_stator = True
machine4.rotor.is_stator = False

machine5 = MachineSyRM(frame=None, shaft=None)
"""Default SynRM of the GUI"""
machine5.stator = LamSlotWind()
machine5.stator.winding = Winding()
machine5.rotor = LamHole()
empty_all(machine5)  # Empty machine
machine5.rotor.hole = list()
machine5.rotor.hole.append(empty_hole(PHoleM50))
machine5.type_machine = 5
machine5.stator.is_stator = True
machine5.rotor.is_stator = False

machine7 = MachineSIPMSM(frame=None, shaft=None)
"""Default SIPMSM of the GUI"""
machine7.stator = LamSlotWind()
machine7.stator.winding = Winding()
machine7.rotor = LamSlotMag()
machine7.rotor.slot = SlotM10()
empty_all(machine7)  # Empty machine
machine7.type_machine = 7
machine7.stator.is_stator = True
machine7.rotor.is_stator = False

machine8 = MachineIPMSM(frame=None, shaft=None)
"""Default IPMSM of the GUI"""
machine8.stator = LamSlotWind()
machine8.stator.winding = Winding()
machine8.rotor = LamHole()
empty_all(machine8)  # Empty machine
machine8.rotor.hole = list()
machine8.rotor.hole.append(empty_hole(PHoleM50, magnet=empty_magnet()))
machine8.type_machine = 8
machine8.stator.is_stator = True
machine8.rotor.is_stator = False

machine9 = MachineWRSM(frame=None, shaft=None)
"""Default WRSM of the GUI"""
machine9.stator = LamSlotWind()
machine9.stator.winding = Winding()
machine9.rotor = LamSlotWind()
machine9.rotor.winding = Winding()
empty_all(machine9)  # Empty machine
machine9.rotor.winding.qs = 1
machine9.rotor.winding.Nlayer = 2
machine9.rotor.winding.is_change_layer = False
machine9.rotor.winding.coil_pitch = 1
machine9.rotor.winding.Ntcoil = 1
machine9.type_machine = 9
machine9.stator.is_stator = True
machine9.rotor.is_stator = False

machine10 = MachineSRM(frame=None, shaft=None)
"""Default SRM of the GUI"""
machine10.stator = LamSlotWind()
machine10.stator.winding = Winding()
machine10.rotor = LamSlot()
empty_all(machine10)  # Empty machine
machine10.type_machine = 10
machine10.stator.is_stator = True
machine10.rotor.is_stator = False

machine11 = MachineLSPM(frame=None, shaft=None)
"""Default LSPM of the GUI"""
machine11.stator = LamSlotWind()
machine11.stator.winding = Winding()
machine11.rotor = LamSquirrelCageMag()
machine11.rotor.winding = WindingSC()
machine11.rotor.hole = list()
machine11.rotor.hole.append(HoleM50())
empty_all(machine11)  # Empty machine
machine11.type_machine = 11
machine11.stator.is_stator = True
machine11.rotor.is_stator = False

# dictionary with all the information to set a SCIM
SCIM_dict: dict[str, Any] = {
    "machine_type": MachineSCIM,
    "init_machine": machine1,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LSC_step,
    "name": "SCIM",
    "img": pixmap_dict["SCIM"],
    "txt": "SCIM (Squirrel Cage Induction Machine)",
}
"""Information to set a SCIM: name, default machine, steps"""
# dictionary with all the information to set a DFIM
DFIM_dict: dict[str, Any] = {
    "machine_type": MachineDFIM,
    "init_machine": machine4,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LSW_step + [SSkew],
    "name": "DFIM",
    "img": pixmap_dict["DFIM"],
    "txt": "DFIM (Doubly Fed Induction Machine)",
}
"""Information to set a DFIM: name, default machine, steps"""
# dictionary with all the information to set a SynRM
SynRM_dict: dict[str, Any] = {
    "machine_type": MachineSyRM,
    "init_machine": machine5,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LH_step,
    "name": "SynRM",
    "img": pixmap_dict["SynRM"],
    "txt": "SynRM (Synchronous Reluctance Machine)",
}
"""Information to set a SynRM: name, default machine, steps"""
# dictionary with all the information to set a SIPMSM
SIPMSM_dict: dict[str, Any] = {
    "machine_type": MachineSIPMSM,
    "init_machine": machine7,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LSM_step,
    "name": "SPMSM",
    "img": pixmap_dict["SPMSM"],
    "txt": "SPMSM (Surface Permanent Magnet Synchronous Machine)",
}
"""Information to set a SIPMSM: name, default machine, steps"""
# dictionary with all the information to set a IPMSM
IPMSM_dict: dict[str, Any] = {
    "machine_type": MachineIPMSM,
    "init_machine": machine8,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LH_step,
    "name": "IPMSM",
    "img": pixmap_dict["IPMSM"],
    "txt": "IPMSM (Interior Permanent Magnet Synchronous Machine)",
}
"""Information to set an IPMSM: name, default machine, steps"""
# dictionary with all the information to set a WRSM
WRSM_dict: dict[str, Any] = {
    "machine_type": MachineWRSM,
    "init_machine": machine9,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LP_step,
    "name": "WRSM",
    "img": pixmap_dict["WRSM"],
    "txt": "WRSM (Wound Rotor Synchronous Machine)",
}
"""Information to set a WRSM: name, default machine, steps"""
# dictionary with all the information to set a SCIM
SRM_dict: dict[str, Any] = {
    "machine_type": MachineSRM,
    "init_machine": machine10,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LS_step,
    "name": "SRM",
    "img": pixmap_dict["SCIM"],
    "txt": "SRM (Switched Reluctance Machine)",
}
"""Information to set a SRM: name, default machine, steps"""
# dictionary with all the information to set a LSPM
LSPM_dict: dict[str, Any] = {
    "machine_type": MachineLSPM,
    "init_machine": machine11,
    "start_step": S_step,
    "stator_step": LSW_step,
    "rotor_step": LSCM_step,
    "name": "LSPM",
    "img": pixmap_dict["LSPM"],
    "txt": "LSPM (Line Start Permanent Magnet)",
}
"""Information to set a LSPM: name, default machine, steps"""

# List of machine types available in the GUI
mach_list: list[dict[str, Any]] = [
    SCIM_dict,
    DFIM_dict,
    SynRM_dict,
    SIPMSM_dict,
    IPMSM_dict,
    WRSM_dict,
    SRM_dict,
    LSPM_dict,
]
"""Machine types of the GUI"""
# To find the correct index according to the machine
mach_index: list[Any] = [mach_dict["machine_type"] for mach_dict in mach_list]
"""Machine classes of the GUI, to find the index of a machine"""
