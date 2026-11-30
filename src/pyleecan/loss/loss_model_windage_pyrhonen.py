    from numpy import array, zeros
    from numpy import sum as np_sum


    def comp_loss(self, meshsol=None):
        """Calculate Windage losses
        Equation from "Design of Rotating Electrical Machines", Second Edition, Pyrhönen, Jokinen, Hrabovcovà p528

        Parameters
        ----------
        self: LossModelWindagePyrhonen
            a LossModelWindagePyrhonen object
        meshsol : MeshSolution
            magnetic meshsolution (default: OutMag.meshsolution, only mesh and groups are used)

        Returns
        -------
        Pjoule_density : ndarray
            loss density function of frequency and elements [W/m3]
        freqs: ndarray
            frequency vector [Hz]
        """

        if self.parent.parent is None:
            raise ValueError("Cannot calculate losses if simu is not in an Output")
        else:
            output = self.parent.parent.parent

        if output.elec is None:
            raise ValueError("Cannot calculate losses if OutElec is None")

        if self.parent.is_get_meshsolution and output.mag is None:
            raise ValueError("Cannot calculate losses if OutMag is None")

        machine = output.simu.machine
        L = machine.rotor.L1
        OP = output.elec.OP
        felec = OP.get_felec()

        Ploss = self.comp_loss_value()

        power = 3

        coeff = Ploss / felec**power

        per_a = output.geo.per_a
        if output.geo.is_antiper_a:
            per_a *= 2

        # Get surface elements for windings
        ms = meshsol if meshsol is not None else output.mag.meshsolution
        Se = ms.mesh.get_element_area()[ms.group["rotor core"]]

        # Constant component and twice the electrical frequency have same joule density values
        freqs = array([felec])
        P_density = zeros((freqs.size, Se.size))
        P_density[0, :] = Ploss / (per_a * L * np_sum(Se))

        self.coeff_dict = {str(power): coeff}

        return P_density, freqs
    import numpy as np

    from ....Functions.MeshSolution.get_frame_meshsolution import get_frame_meshsolution


    def comp_loss_freq(self):
        """Calculate Windage losses
        Equation from "Design of Rotating Electrical Machines", Second Edition, Pyrhönen, Jokinen, Hrabovcovà p528

        Parameters
        ----------
        self: LossModelWindagePyrhonen
            a LossModelWindagePyrhonen object

        Returns
        -------
        Pjoule_density : ndarray
            loss density function of frequency and elements [W/m3]
        freqs: ndarray
            frequency vector [Hz]
        """

        if self.parent.parent is None:
            raise ValueError("Cannot calculate losses if simu is not in an Output")
        else:
            output = self.parent.parent.parent

        if output.elec is None:
            raise ValueError("Cannot calculate losses if OutElec is None")

        if self.parent.is_get_meshsolution and output.mag is None:
            raise ValueError("Cannot calculate losses if OutMag is None")

        # Get magnetic meshsolution (airgap group contains elements of both stator and rotor frames)
        meshsol, _ = get_frame_meshsolution(output, self.group, "windage losses")

        # Get element indices associated to airgap group
        Igrp = list(meshsol.group[self.group])

        machine = output.simu.machine
        L = machine.rotor.L1
        OP = output.elec.OP
        felec = OP.get_felec()

        Ploss = self.comp_loss_value()

        power = 3

        coeff = Ploss / felec**power

        # Get mesh spatial symmetries (including (anti)-periodicities)
        per_a = meshsol.mesh.sym

        # Get surface elements for airgap
        Se = meshsol.mesh.get_element_area()[Igrp]

        # Compute the loss density for each element
        # When distributing windage losses on airgap elements, missing area of sliding band
        freqs = np.array([felec])
        Pwindage_density = np.zeros((freqs.size, Se.size))
        Pwindage_density[0, :] = Ploss / (per_a * L * np.sum(Se))

        Pwindage_dict = {"Airgap windage losses": np.array([Ploss])}

        self.coeff_dict = {str(power): coeff}

        return Pwindage_density, Pwindage_dict, freqs
