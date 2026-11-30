    from numpy import array, pi

    from ....Classes.Data1D import Data1D
    from ....Classes.DataLinspace import DataLinspace
    from ....Classes.Norm_indices import Norm_indices


    def comp_axis_phase(self, lamination, per_a=None, is_apera=None, Phase_in=None):
        """Compute phase axes for given lamination

        Parameters
        ----------
        self : Input
            an Input object
        lamination: Lamination
            a Lamination object
        per_a : int
            time periodicity
        Phase_in: Data
            Input phase axis

        Returns
        -------
        Phase: Data
            Requested phase axis
        """

        Phase = None

        if Phase_in is not None:
            Phase = Phase_in.copy()

        else:
            name_phase = lamination.get_name_phase()

            if len(name_phase) > 1:
                if per_a is not None and is_apera is not None:
                    sym_dict = dict()
                    if is_apera:
                        per_a *= 2
                        sym_dict["antiperiod"] = per_a
                    elif per_a > 1:
                        sym_dict["period"] = per_a

                    # Creating the data object
                    Phase = DataLinspace(
                        name="phase",
                        unit="rad",
                        initial=0,
                        final=2 * pi / per_a,
                        number=int(len(name_phase) / per_a),
                        include_endpoint=False,
                        symmetries=sym_dict,
                        normalizations={"bar_id": Norm_indices()},
                        is_overlay=True,
                        # filter={"Phase": []},
                    )
                else:
                    # Creating the data object
                    Phase = Data1D(
                        name="phase",
                        unit="rad",
                        values=array(name_phase),
                        is_components=True,
                        is_overlay=True,
                        filter={"Phase": []},
                    )
            elif len(name_phase) == 1:
                # Creating the data object
                Phase = DataLinspace(
                    name="phase",
                    unit="rad",
                    initial=0,
                    final=2 * pi,
                    number=1,
                    include_endpoint=False,
                    normalizations={"bar_id": Norm_indices()},
                    is_overlay=True,
                    # filter={"Phase": []},
                )

        return Phase
    from numpy import pi

    from ....Classes.Data1D import Data1D
    from ....Classes.DataLinspace import DataLinspace
    from ....Classes.Norm_affine import Norm_affine
    from ....Classes.Norm_ref import Norm_ref


    def comp_axis_time(self, p, per_t=None, is_antiper_t=None, Time_in=None):
        """Compute time axis, with or without periodicities and including normalizations

        Parameters
        ----------
        self : Input
            an Input object
        p: int
            Number of pole pairs
        per_t : int
            time periodicity
        is_antiper_t : bool
            if the time axis is antiperiodic
        Time_in: Data
            Input time axis

        Returns
        -------
        Time: Data
            Requested Time axis
        """

        f_elec = self.OP.get_felec(p=p)
        N0 = self.OP.get_N0(p=p)
        A0 = self.angle_rotor_initial

        # Setup normalizations for time and angle axes
        norm_time = {
            "elec_order": Norm_ref(ref=f_elec),
            "mech_order": Norm_ref(ref=N0 / 60),
            "angle_elec": Norm_ref(ref=self.current_dir / (2 * pi * f_elec)),
            "angle_rotor": Norm_affine(
                slope=self.rot_dir * N0 * 360 / 60, offset=A0 * 180 / pi
            ),
        }

        # Compute Time axis based on input one
        if Time_in is not None:
            if per_t is None or is_antiper_t is None:
                # Get periodicity from input Time axis
                per_t, is_antiper_t = Time_in.get_periodicity()
                per_t = int(per_t / 2) if is_antiper_t else per_t
            # Get axis on given periodicities
            Time = Time_in.get_axis_periodic(Nper=per_t, is_aper=is_antiper_t)
            Time.normalizations = norm_time

        # Create time axis
        elif self.time is None:
            # Create time axis as a DataLinspace
            if self.t_final is not None:
                # Enforce final time
                t_final = self.t_final
            elif self.Nrev is not None:
                # Set final time depending on rotor speed and number of revolutions
                t_final = 60 / self.OP.N0 * self.Nrev
            else:
                # Set final time to p times the number of electrical periods
                t_final = p / f_elec
            # Create time axis as a DataLinspace
            Time = DataLinspace(
                name="time",
                unit="s",
                initial=0,
                final=t_final,
                number=self.Nt_tot,
                include_endpoint=False,
                normalizations=norm_time,
            )
            # Add time (anti-)periodicity
            if per_t > 1 or is_antiper_t:
                Time = Time.get_axis_periodic(per_t, is_antiper_t)
        else:
            # Load time data
            time = self.time.get_data()
            self.Nt_tot = time.size
            Time = Data1D(name="time", unit="s", values=time, normalizations=norm_time)
            # Add time (anti-)periodicity
            sym_t = dict()
            if is_antiper_t:
                sym_t["antiperiod"] = per_t
            elif per_t > 1:
                sym_t["period"] = per_t
            Time.symmetries = sym_t
            Time = Time.to_linspace()

        return Time
