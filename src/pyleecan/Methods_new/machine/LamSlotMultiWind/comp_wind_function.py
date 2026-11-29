import numpy as np


def comp_wind_function(self, angle: np.ndarray | None = None, Na: int = 2048, alpha_mmf0: float = 0, per_a: int = 1) -> np.ndarray:
    """Computation of the winding function for the lamination.
    By convention a tooth is centered on the X axis

    Parameters
    ----------
    self : LamSlotMultiWind
        A LamSlotMultiWind object
    angle : ndarray
        Space discretization to compute the winding functions
    Na : int
        Number of angular points for the winding function (not used if angle is set)
    alpha_mmf0 : float
        Angle to shift the winding function (Default value = 0)
    per_a : int
        Spatial periodicity factor

    Returns
    -------
    wf: ndarray
        Winding function Matrix (qs,Na)
    """

    # Space discretization
    from ....Classes_pydantic.machine.conductor import Conductor
    if angle is None:
        angle = np.linspace(0, np.pi * 2 / per_a, Na, endpoint=False)
    else:
        Na = angle.size

    qs = self.winding.qs  # number of phases
    # Number of point on rad and tan direction
    Nrad, Ntan = self.winding.get_dim_wind(lam=self)
    Zs = self.get_Zs()  # Number of slot
    Zs0 = int(Zs / per_a)

    if self.sym_dict_enforced is not None:
        slot_list = self.slot_list[0:Zs0]
    else:
        slot_list = self.slot_list

    wind_mat = self.winding.get_connection_mat(Zs, lam=self)
    # sum wind_mat along Nlay_rad axis
    wind_mat = np.sum(wind_mat, axis=0)

    # angle of the center of the slots
    # By convention a tooth is centered on the X axis
    alpha_slot = self.alpha[:Zs0]

    if alpha_mmf0 != 0:
        angle = (angle - alpha_mmf0) % (2 * np.pi)

    wf = np.zeros((qs, Na))
    for ii, slot in enumerate(slot_list):
        slot_angle = slot.comp_angle_active_eq(lam=self)
        slot_opening = slot.comp_angle_opening(lam=self)
        for n in range(Ntan):
            # [Na, Zs]
            alpha_lay = np.linspace(
                -slot_angle / 2, slot_angle / 2, Ntan + 1, endpoint=False
            )[1:]
            Xalpha_slot, Xangle = np.meshgrid(alpha_slot[ii] + alpha_lay[n], angle)

            Xwind = np.zeros((1, Zs0, qs))
            Xwind[0, :, :] = wind_mat[n, 0:Zs0, :]
            # Extended winding matrix [Na, Zs, qs]
            Xwind = np.repeat(Xwind, Na, axis=0)
            # Single winding function in every slot and angle for nth layer [Na, Zs]
            Xwf = -0.5 * Conductor.comp_cond_function(Xalpha_slot, slot_opening, Xangle)

            for q in range(qs):
                wf[q, :] += np.sum(Xwind[n, ii, q] * Xwf, axis=1)

    if per_a > 1:
        wf = wf - np.mean(wf, axis=1)[:, None]

    return wf
