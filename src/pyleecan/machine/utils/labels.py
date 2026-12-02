## Lamination Label
"""Labels of the surfaces and of the lines."""

STATOR_LAB = "Stator"
"""Label of a stator lamination"""
ROTOR_LAB = "Rotor"
"""Label of a rotor lamination"""
NO_LAM_LAB = "None"
"""Label in place of a lamination when there is none (air gap without lamination)"""
# Short Lamination label alternative
STATOR_LAB_S = "STA"
"""Short label of a stator lamination"""
ROTOR_LAB_S = "ROT"
"""Short label of a rotor lamination"""

## Surface label
LAM_LAB = "Lamination"
"""Label of the surface of a lamination"""
SHAFT_LAB = "Shaft"
"""Label of the surface of the shaft"""
BORE_LAB = "Bore"
"""Label of the bore (radius on the air gap side of a lamination)"""
YOKE_LAB = "Yoke"
"""Label of the yoke (radius opposite to the air gap)"""
SLID_LAB = "SlidingBand"
"""Label of the sliding band (FEMM)"""
WIND_LAB = "Winding"
"""Label of the surface of a winding"""
SOP_LAB = "SlotOpening"
"""Label of the surface of a slot opening"""
WEDGE_LAB = "SlotWedge"
"""Label of the surface of a slot wedge"""
BAR_LAB = "Bar"
"""Label of the surface of a bar of a squirrel cage"""
HOLEV_LAB = "HoleVoid"
"""Label of the surface of a hole without magnet"""
HOLEM_LAB = "HoleMag"
"""Label of the surface of a magnet in a hole"""
MAG_LAB = "Magnet"
"""Label of the surface of a magnet"""
AIRGAP_LAB = "Airgap"
"""Label of the surface of the air gap"""
NO_MESH_LAB = "NoMesh"
"""Label of a surface which is not meshed"""
VENT_LAB = "Ventilation"
"""Label of the surface of a ventilation duct"""
TOOTH_LAB = "Tooth"
"""Label of the surface of a tooth"""
AIRBOX_LAB = "Airbox"
"""Label of the surface of the air box around the machine"""
NOTCH_LAB = "Notch"
"""Label of the surface of a notch"""
KEY_LAB = "Key"
"""Label of the surface of a key (in a notch)"""
# Short Surface label alternative
LAM_LAB_S = "Lam"
"""Short label of a lamination surface"""
HOLEV_LAB_S = "HV"
"""Short label of a hole without magnet"""
WIND_LAB_S = "Wind"
"""Short label of a winding"""
HOLEM_LAB_S = "HM"
"""Short label of a magnet in a hole"""
VENT_LAB_S = "Vent"
"""Short label of a ventilation duct"""

## Line Property dict
DRAW_PROP_LAB = "IS_DRAW"
"""Key of the line properties: True to draw the line"""
BOUNDARY_PROP_LAB = "Boundary"
"""Key of the line properties: name of the boundary condition of the line"""
# Line where BC can be applied but not always
COND_BOUNDARY_PROP_LAB = "ConditionalBoundary"
"""Key of the line properties: boundary condition applied only in some cases"""
RIGHT_LAB = "Right"
"""Label of the right side (on the x axis)"""
LEFT_LAB = "Left"
"""Label of the left side"""
BOT_LAB = "Bot"
"""Label of the bottom side"""
TOP_LAB = "Top"
"""Label of the top side"""
YS_LAB = "YokeSide"
"""Label of the side lines of the yoke"""
YSN_LAB = YS_LAB + NOTCH_LAB
"""Label of the side lines of the yoke with a notch"""
YSM_LAB = YS_LAB + MAG_LAB
"""Label of the side lines of the yoke at a magnet"""
YSK_LAB = YS_LAB + KEY_LAB
"""Label of the side lines of the yoke at a key"""
YSR_LAB = YS_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the yoke"""
YSL_LAB = YS_LAB + "-" + LEFT_LAB
"""Label of the left side line of the yoke"""
YSNR_LAB = YSN_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the yoke with a notch"""
YSNL_LAB = YSN_LAB + "-" + LEFT_LAB
"""Label of the left side line of the yoke with a notch"""
YSMR_LAB = YSM_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the yoke at a magnet"""
YSML_LAB = YSM_LAB + "-" + LEFT_LAB
"""Label of the left side line of the yoke at a magnet"""
YSKR_LAB = YSK_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the yoke at a key"""
YSKL_LAB = YSK_LAB + "-" + LEFT_LAB
"""Label of the left side line of the yoke at a key"""
# Shaft BC properties
SHAFTS_LAB = "ShaftSide"
"""Label of the side lines of the shaft"""
SHAFTSR_LAB = SHAFTS_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the shaft"""
SHAFTSL_LAB = SHAFTS_LAB + "-" + LEFT_LAB
"""Label of the left side line of the shaft"""
SHAFTR_LAB = "ShaftRadius"
"""Label of the radius of the shaft"""
# AirBox BC properties
AIRBOX_S_LAB = "ABSide"
"""Label of the side lines of the air box"""
AIRBOX_SR_LAB = AIRBOX_S_LAB + "-" + RIGHT_LAB
"""Label of the right side line of the air box"""
AIRBOX_SL_LAB = AIRBOX_S_LAB + "-" + LEFT_LAB
"""Label of the left side line of the air box"""
AIRBOX_R_LAB = "ABRadius"
"""Label of the outer radius of the air box"""
# Sliding Band BC properties
SBS_TR_LAB = "sliding_sideline_" + TOP_LAB + "_" + RIGHT_LAB
"""Label of the top right side line of the sliding band"""
SBS_TL_LAB = "sliding_sideline_" + TOP_LAB + "_" + LEFT_LAB
"""Label of the top left side line of the sliding band"""
SBS_BR_LAB = "sliding_sideline_" + BOT_LAB + "_" + RIGHT_LAB
"""Label of the bottom right side line of the sliding band"""
SBS_BL_LAB = "sliding_sideline_" + BOT_LAB + "_" + LEFT_LAB
"""Label of the bottom left side line of the sliding band"""
SBR_B_LAB = "sliding_radius_" + BOT_LAB
"""Label of the bottom radius of the sliding band"""
SBR_T_LAB = "sliding_radius_" + TOP_LAB
"""Label of the top radius of the sliding band"""
# Airgap  BC properties
AS_TR_LAB = "airgap_sideline_" + TOP_LAB + "_" + RIGHT_LAB
"""Label of the top right side line of the air gap"""
AS_TL_LAB = "airgap_sideline_" + TOP_LAB + "_" + LEFT_LAB
"""Label of the top left side line of the air gap"""
AS_BR_LAB = "airgap_sideline_" + BOT_LAB + "_" + RIGHT_LAB
"""Label of the bottom right side line of the air gap"""
AS_BL_LAB = "airgap_sideline_" + BOT_LAB + "_" + LEFT_LAB
"""Label of the bottom left side line of the air gap"""
AR_B_LAB = "airgap_radius_" + BOT_LAB
"""Label of the bottom radius of the air gap"""
AR_T_LAB = "airgap_radius_" + TOP_LAB
"""Label of the top radius of the air gap"""

RADIUS_PROP_LAB = "LamRadius"
"""Key of the line properties: the line is a radius of the lamination (bore or yoke)"""
MAGNET_PROP_LAB = "MagnetLines"
"""Key of the line properties: name of the magnet side of the line"""
MESH_PROP_LAB = "Mesh"
"""Key of the line properties: mesh of the line (not used)"""


def decode_label(label):
    """Spit the label to return a dict with the main information"""
    label_dict = {"full": label}
    label_split = label.split("_")

    # Decode Lamination label
    if len(label_split) > 0:
        # Label like "Stator-X"
        label_dict["lam_label"] = label_split[0]
        if "-" in label_split[0]:
            label_dict["lam_type"] = label_split[0].split("-")[0]
            label_dict["lam_id"] = label_split[0].split("-")[1]
        else:
            label_dict["lam_type"] = label_split[0]
            label_dict["lam_id"] = 0
    # Decode surf type
    if len(label_split) > 1:
        label_dict["surf_type"] = label_split[1]
    # Decode surf index
    if len(label_split) > 2 and label_split[2].count("-") == 2:
        label_dict["index"] = label_split[2]
        id_list = label_dict["index"].split("-")
        label_dict["R_id"] = int(id_list[0][1:])
        label_dict["T_id"] = int(id_list[1][1:])
        label_dict["S_id"] = int(id_list[2][1:])

    return label_dict


def update_RTS_index(
    label: str | None = None,
    label_dict: dict | None = None,
    R_id: int | None = None,
    T_id: int | None = None,
    S_id: int | None = None,
    surf_type_label: str | None = None,
):
    """Update the index part of a label
    Stator_Winding_R0-T0-S0 => Stator_Winding_RX-TY-SZ

    Parameters
    ----------
    label : str
        Label to update
    label_dict : dict
        Split dict of the label (to avoid decoding twice)
    R_id : int
        Radial index to use
    T_id : int
        Tangantial index to use
    S_id : int
        Slot index to use
    surf_type_label : str
        To overwritte the surf_type part of the label

    Returns
    -------
    label : str
        Updated label
    """
    if label_dict is None:
        label_dict = decode_label(label)
    assert label_dict is not None
    if R_id is not None:
        label_dict["R_id"] = R_id
    if T_id is not None:
        label_dict["T_id"] = T_id
    if S_id is not None:
        label_dict["S_id"] = S_id
    if surf_type_label is not None:
        label_dict["surf_type"] = surf_type_label

    return (
        label_dict["lam_label"]
        + "_"
        + label_dict["surf_type"]
        + "_R"
        + str(label_dict["R_id"])
        + "-T"
        + str(label_dict["T_id"])
        + "-S"
        + str(label_dict["S_id"])
    )


def get_obj_from_label(machine, label=None, label_dict=None):
    """Return the object from the machine corresponding to the label"""
    if label_dict is None:
        label_dict = decode_label(label)
    if label_dict["lam_label"] is NO_LAM_LAB:
        raise NotImplementedError(label_dict["full"] + " is not available yet")

    lam_obj = machine.get_lam_by_label(label_dict["lam_label"])
    if LAM_LAB in label_dict["surf_type"]:
        return lam_obj
    elif (
        WIND_LAB in label_dict["surf_type"]
        or BAR_LAB in label_dict["surf_type"]
        or WIND_LAB_S in label_dict["surf_type"]
    ):
        return lam_obj
    elif VENT_LAB in label_dict["surf_type"]:
        return lam_obj.axial_vent[label_dict["R_id"]]
    elif HOLEV_LAB in label_dict["surf_type"] or HOLEV_LAB_S in label_dict["surf_type"]:
        return lam_obj.get_hole_list()[label_dict["R_id"]]
    elif HOLEM_LAB in label_dict["surf_type"] or HOLEM_LAB_S in label_dict["surf_type"]:
        hole = lam_obj.get_hole_list()[label_dict["R_id"]]
        return hole.get_magnet_dict()["magnet_" + str(label_dict["T_id"])]
    elif MAG_LAB in label_dict["surf_type"]:
        return lam_obj.get_magnet_by_label(label_dict=label_dict)
    elif KEY_LAB in label_dict["surf_type"]:
        return lam_obj.notch[label_dict["R_id"]].key_mat
    raise NotImplementedError(label_dict["full"] + " is not available yet")


def short_label(label):
    """Returns a short version of a label"""
    label_dict = decode_label(label)
    # Short Lamination name
    label_dict["lam_label"] = label_dict["lam_label"].replace(STATOR_LAB, STATOR_LAB_S)
    label_dict["lam_label"] = label_dict["lam_label"].replace(ROTOR_LAB, ROTOR_LAB_S)
    # Short Surface name
    label_dict["surf_type"] = label_dict["surf_type"].replace(LAM_LAB, LAM_LAB_S)
    label_dict["surf_type"] = label_dict["surf_type"].replace(WIND_LAB, WIND_LAB_S)
    label_dict["surf_type"] = label_dict["surf_type"].replace(HOLEV_LAB, HOLEV_LAB_S)
    label_dict["surf_type"] = label_dict["surf_type"].replace(HOLEM_LAB, HOLEM_LAB_S)
    label_dict["surf_type"] = label_dict["surf_type"].replace(VENT_LAB, VENT_LAB_S)

    # Build the new label
    label = label_dict["lam_label"] + "_" + label_dict["surf_type"]
    if "index" in label_dict:
        label += "_" + label_dict["index"]
    return label
