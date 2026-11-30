    def set_FEMM_wind_material(femm, materials, cname, Jcus=0, Cduct=None, dwire=None):
        """Create or update the property of a winding material

        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        materials: list
            list the name of all materials
        cname: str
            name of the material to create/update
        Jcus : float
            Applied source current density [A/mm^2]
        Cduct : float
            Electrical conductivity of the material [MS/m]
        dwire : float
            Diameter of each of the wire’s constituent strand [mm]

        Returns
        -------
        circuits : list
            list the name of the circuits in FEMM

        """
        if cname not in materials:
            # Create a new material
            femm.mi_addmaterial(
                cname,
                1,  # Relative permeability in the x- or r-direction
                1,  # Relative permeability in the y- or z-direction
                0,  # Permanent magnet coercivity [A/m]
                Jcus,
                Cduct,
                0,  # Lamination thickness [mm]
                0,  # Hysteresis lag angle [deg], (used for nonlinear BH curves)
                1,  # Fraction of the volume occupied per lamination that is actually filled withiron
                0,  # LamType (Not laminated)
                0,  # Hysteresis lag [deg] in the x-direction for linear problems
                0,  # Hysteresis lag [deg] in the y-direction for linear problems
                1,  # Number of strands in the wire build
                dwire,
            )
            materials.append(cname)

        return materials
    # -*- coding: utf-8 -*-
    from numpy import pi, angle

    from ...Functions.FEMM.set_FEMM_circuit_prop import set_FEMM_circuit_prop


    def update_FEMM_simulation(
        femm,
        FEMM_dict,
        is_internal_rotor,
        is_sliding_band,
        angle_rotor,
        Is,
        Ir,
        ii,
    ):
        """Update the simulation by changing the rotor position and
        updating the currents
        Parameters
        ----------
        femm : FEMMHandler
            client to send command to a FEMM instance
        FEMM_dict : dict
            Dictionary containing main FEMM definition / properties
        is_internal_rotor: bool
            True if it is an Internal Rotor topology
        is_sliding_band: bool
            True if it is an Internal Rotor topology
        angle_rotor: ndarray
            Vector of rotor angular position over time [Nt,]
        Is : ndarray
            Stator currents function of phase and time [qs,Nt]
        Ir : ndarray
            Rotor currents function of phase and time [qr,Nt]
        ii : int
            Time step index
        """

        if is_sliding_band:  # No rotation without sliding band.
            # Rotor rotation using sliding band
            if is_internal_rotor:
                femm.mi_modifyboundprop("bc_ag2", 10, 180 * angle_rotor[ii] / pi)
            else:
                femm.mi_modifyboundprop("bc_ag2", 11, 180 * angle_rotor[ii] / pi)

        else:
            # Select and rotate rotor groups
            femm.mi_seteditmode("group")
            for key, val in FEMM_dict["groups"]["lam_group_list"].items():
                if "Rotor" in key:
                    for ind in val:
                        femm.mi_selectgroup(ind)
            femm.mi_moverotate(0, 0, 180 * angle_rotor[ii] / pi)

        # Update currents
        if Is is not None or Ir is not None:
            circuits = FEMM_dict["circuits"]
            for label in circuits:
                if "Circs" in label and Is is not None:  # Stator
                    set_FEMM_circuit_prop(
                        femm,
                        circuits,
                        label,
                        Is[:, ii],
                    )
                if "Circr" in label and Ir is not None:  # Rotor
                    set_FEMM_circuit_prop(
                        femm,
                        circuits,
                        label,
                        Ir[:, ii],
                    )
def comp_FEMM_Jcus(lam, cname, I, j_t0, is_mmf):
    """Compute the current density for FEMM [A/mm2]"""

    Npcp = lam.winding.Npcp  # number of parallel circuits  per phase (maximum 2p)
    (Nrad, Ntan) = lam.winding.get_dim_wind()
    Nwpc = Nrad * Ntan  # total number of wires / strands in parallel per coil
    Ksfill = lam.comp_fill_factor()
    Swire = lam.winding.conductor.comp_surface_active()
    # Decode the label
    q_id = int(cname[2:-1])
    if cname[-1] == "-":
        s = -1
    else:
        s = 1

    if I is None:
        Jcus = 0
    else:
        Jcus = s * 1e-6 * Ksfill * (I[q_id, j_t0] / Npcp) * is_mmf / Swire / Nwpc

    return Jcus
# -*- coding: utf-8 -*-


def create_FEMM_bar(femm, is_mmfr, rho, materials):
    """Create the property for LamSquirrel cage on the rotor

    Parameters
    ----------
    femm : FEMMHandler
        client to send command to a FEMM instance
    is_mmfr : bool
        1 to compute the rotor magnetomotive force / rotor magnetic field
    rho : float
        the Resistivity at 20°C
    materials : list
        List of materials already created in FEMM

    Returns
    -------
    (str, list)
        material name "Rotor Bar", updated materials

    """

    if is_mmfr:
        if "Rotor Bar" not in materials:
            femm.mi_addmaterial(
                "Rotor Bar", 1, 1, 0, 0, 1e-6 / rho, 0, 0, 1, 0, 0, 0, 0, 0
            )
            materials.append("Rotor Bar")
    else:
        if "Rotor Bar" not in materials:
            # replacing the rotor bars by air
            femm.mi_addmaterial("Rotor Bar", 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0)
            materials.append("Rotor Bar")

    return "Rotor Bar", materials
