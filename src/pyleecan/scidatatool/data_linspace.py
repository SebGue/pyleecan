    from ....Classes.Norm_vector import Norm_vector
    from ....Functions.SciDataTool import AxisError


    def get_axis_periodic(self, Nper, is_aper=False):
        """Returns the vector 'axis' taking symmetries into account.

        Parameters
        ----------
        self: DataLinspace
            a DataLinspace object
        Nper: int
            number of periods
        is_antiperiod: bool
            return values on a semi period (only for antiperiodic signals)

        Returns
        -------
        New_axis: DataLinspace
            Axis with requested (anti-)periodicities
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.DataLinspace", fromlist=["DataLinspace"])
        DataLinspace = module.DataLinspace

        try:
            # Reduce axis to the given periodicity
            Nper = Nper * 2 if is_aper else Nper
            values = self.get_values()
            N = self.get_length()

            if N % Nper != 0:
                raise AxisError("length of axis is not divisible by the number of periods")
            values_per = values[: int(N / Nper)]
            for norm in self.normalizations.values():
                if isinstance(norm, Norm_vector):
                    norm.vector = norm.vector[: int(N / Nper)]

            if is_aper:
                sym = "antiperiod"
            else:
                sym = "period"

            if Nper == 1 and sym == "period":
                symmetries = dict()
            else:
                symmetries = {sym: Nper}

            New_axis = DataLinspace(
                initial=self.initial,
                final=values_per[-1],
                number=int(N / Nper),
                include_endpoint=True,
                name=self.name,
                unit=self.unit,
                symmetries=symmetries,
                normalizations=self.normalizations.copy(),
                is_components=self.is_components,
                symbol=self.symbol,
            )

        except AxisError:
            # Periodicity cannot be applied, return full axis
            New_axis = self.copy()

        return New_axis
    from ....Functions.SciDataTool import AxisError


    def get_length(self, is_oneperiod=False, is_antiperiod=False, is_smallestperiod=False):
        """Returns the length of the axis taking symmetries into account.
        Parameters
        ----------
        self: DataLinspace
            a DataLinspace object
        is_oneperiod: bool
            return values on a single period
        is_antiperiod: bool
            return values on a semi period (only for antiperiodic signals)
        Returns
        -------
        Length of axis
        """

        if self.number is None:
            N = round((self.final - self.initial + self.step) / self.step)
        else:
            N = self.number

        # Rebuild symmetries
        if is_smallestperiod:
            return N
        elif is_antiperiod:
            if "antiperiod" in self.symmetries:
                return N
            else:
                raise AxisError("axis has no antiperiodicity")
        elif is_oneperiod:
            if "antiperiod" in self.symmetries:
                return N * 2
            elif "period" in self.symmetries:
                return N
            else:
                return N
        else:
            if "antiperiod" in self.symmetries:
                return N * self.symmetries["antiperiod"]
            elif "period" in self.symmetries:
                return N * self.symmetries["period"]
            else:
                return N
