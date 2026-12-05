"""Names of the machines of the library by class, for the types of ``load_machine``.

Written by ``tools/library/write_machine_names.py`` from ``library/machine``: do not edit.
"""

from typing import Literal

MachineIPMSMName = Literal[
    "BMW_i3",
    "IPMSM_B",
    "IPMSM_xxx",
    "Jaguar_I_Pace",
    "Jaguar_I_Pace_no_skew",
    "LSRPM_001",
    "Slotless_CEFC",
    "Stellantis_IPMSM_test",
    "Stellantis_IPMSM_test_doubleV",
    "Tesla_model_3",
    "Toyota_Prius",
    "Toyota_Prius_6phases",
    "Toyota_Prius_DXF",
    "Toyota_Prius_loss",
]
"""Machines of the library of class MachineIPMSM"""

MachineLSPMName = Literal["LSPM_001"]
"""Machines of the library of class MachineLSPM"""

MachineSCIMName = Literal[
    "AUDI_eTron",
    "Railway_Traction",
    "SCIM_006",
    "SCIM_010",
    "SCIM_5kw_Zaheer",
    "SCIM_5kw_Zaheer_no_skew",
    "SCIM_L2EP_48s_2p",
    "TESLA_S",
]
"""Machines of the library of class MachineSCIM"""

MachineSIPMSMName = Literal[
    "Benchmark",
    "Protean_InWheel",
    "SIPMSM_001",
    "slotless_M18",
    "SPMSM_001",
    "SPMSM_002",
    "SPMSM_003",
    "SPMSM_015",
    "SPMSM_020",
    "SPMSM_18s16p_loss",
    "SPMSM_LamSlotMultiWind",
    "SPMSM_skew",
]
"""Machines of the library of class MachineSIPMSM"""

MachineSyRMName = Literal["SynRM_001"]
"""Machines of the library of class MachineSyRM"""

MachineWRSMName = Literal["Renault_Zoe"]
"""Machines of the library of class MachineWRSM"""
