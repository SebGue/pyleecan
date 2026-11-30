    def comp_skin_effect(self):
        """Compute the skin effect factors (update value in object)

        Parameters
        ----------
        self : EEC
            An EEC objects
        """

        assert self.OP is not None
        assert self.Tsta is not None
        assert self.Trot is not None
        machine = self.get_machine_from_parent()
        CondS = machine.stator.winding.conductor
        felec = self.OP.get_felec()

        # compute skin_effect on stator side
        self.Xkr_skinS = CondS.comp_skin_effect_resistance(
            freq=felec, T_op=self.Tsta, T_ref=20
        )

        self.Xke_skinS = CondS.comp_skin_effect_inductance(
            freq=felec, T_op=self.Tsta, T_ref=20
        )
    def get_machine_from_parent(self):
        """Get machine object from parent

        Parameters
        ----------
        self : EEC
            an EEC object

        Returns
        ----------
        machine : Machine
            a Machine object
        """

        parent = self.parent
        # Try to find simulation parent (output.simu.elec.eec)
        while parent is not None and not hasattr(parent, "machine"):
            parent = parent.parent

        if parent is not None and hasattr(parent, "machine"):
            return parent.machine
        else:
            # Try to find output parent (output.elec.eec)
            parent = self.parent
            while parent is not None and not hasattr(parent, "simu"):
                parent = parent.parent
            if parent is not None:
                return parent.simu.machine
            else:
                return None
    # -*- coding: utf-8 -*-
    from ..EEC import AbstractClassError


    def solve(self):
        """Compute the parameters dict for the equivalent electrical circuit

        Parameters
        ----------
        self : EEC
            an EEC object

        Returns
        ------
        out_dict : dict
            Dict containing all magnetic quantities that have been calculated in EEC
        """

        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )
    # -*- coding: utf-8 -*-
    from ..EEC import AbstractClassError


    def solve_PWM(self, output):
        """Get stator current harmonics due to PWM harmonics

        Parameters
        ----------
        self : EEC
            an EEC object
        output: Output
            An Output object
        is_dqh_freq: bool
            True to consider frequencies in dqh frame

        Returns
        ------
        Is_PWM : DataFreq
            Stator current harmonics as DataFreq
        """
        raise AbstractClassError(
            "EEC is an abstract class, please create one of its daughters."
        )
