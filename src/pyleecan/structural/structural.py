    from ....Methods.Simulation.Input import InputError
    from ....Classes.OutStruct import OutStruct


    def comp_axes(self, output):
        """Compute axes used for the Structural module

        Parameters
        ----------
        self : Structural
            a Structural object
        output : Output
            an Output object (to update)
        """
        if self.parent is None:
            raise InputError("The Structural object must be in a Simulation object to run")
        if self.parent.parent is None:
            raise InputError("The Simulation object must be in an Output object to run")

        # setup OutStruct if None
        if self.parent.parent.struct is None:
            self.parent.parent.struct = OutStruct()

        output.struct.axes_dict = dict()

        for key, val in output.geo.axes_dict.items():
            output.struct.axes_dict[key] = val
    # -*- coding: utf-8 -*-

    from ....Methods.Simulation.Input import InputError


    def run(self):
        """Run the Structural module"""
        if self.parent is None:
            raise InputError(
                "ERROR: The Structural object must be in a Simulation object to run"
            )
        if self.parent.parent is None:
            raise InputError(
                "ERROR: The Simulation object must be in an Output object to run"
            )

        output = self.parent.parent

        self.comp_axes(output)

        group = self.force.group  # Magnetic force target

        # Init model, generate or import mechanical mesh
        self.init_mechanical_model(output, group)

        # Compute the magnetic force according to the Force model
        self.force.comp_force(output)
