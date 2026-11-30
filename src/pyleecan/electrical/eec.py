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
