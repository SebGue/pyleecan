def comp_angle_rotor_initial(self) -> float:
    """Compute rotor initial angle between rotor and stator d-axes
    Parameters
    ----------
    self : MachineSync
        A: MachineSync object
    Returns
    -------
    angle_rotor_initial: float
        rotor initial angle given by the difference of rotor and stator d-axes [rad]
    """

    return self.stator.comp_angle_d_axis(machine=self) - self.rotor.comp_angle_d_axis(
        machine=self
    )
