    from ....Functions.SciDataTool import AxisError


    def check_filter(self):
        """Check if filter is correctly defined
        Parameters
        ----------
        self: Data1D
            a Data1D object
        Returns
        -------
        keys: list
            list of filter keys in same order as in values
        """
        keys = []
        for i, value in enumerate(self.values):
            items = value.split(self.delimiter)
            if len(items) != len(self.filter.keys()):
                raise AxisError("Filter is not correctly defined")
            for item in items:
                is_match = False
                for key in self.filter:
                    if item in self.filter[key]:
                        is_match = True
                        if i == 0:
                            keys.append(key)
                if not is_match:
                    raise AxisError("Missing item in filter: " + item)

        return keys
    from ....Classes.Norm_vector import Norm_vector
    from ....Functions.SciDataTool import AxisError


    def get_axis_periodic(self, Nper, is_aper=False):
        """Returns the vector 'axis' taking symmetries into account.

        Parameters
        ----------
        self: Data1D
            a Data1D object
        Nper: int
            number of periods
        is_aper: bool
            return values on a semi period (only for antiperiodic signals)

        Returns
        -------
        New_axis: Data1D
            Axis with requested (anti-)periodicities
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.Data1D", fromlist=["Data1D"])
        Data1D = module.Data1D

        try:
            # Reduce axis to the given periodicity
            Nper = Nper * 2 if is_aper else Nper
            values = self.values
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

            New_axis = Data1D(
                values=values_per,
                name=self.name,
                unit=self.unit,
                symmetries=symmetries,
                normalizations=self.normalizations,
                is_components=self.is_components,
                symbol=self.symbol,
            )

        except AxisError:
            # Periodicity cannot be applied, return full axis
            New_axis = self.copy()

        return New_axis
    from ....Functions.SciDataTool import AxisError


    def get_filter(self, filter_dict):
        """Get filtering indices
        Parameters
        ----------
        self: Data1D
            a Data1D object
        filter_dict: dict
            a dict of the values to filter (keep values defined in filter_dict)
        Returns
        -------
        indices: list
            list of indices to use to get corresponding filter
        """

        # Check that keys in filter_dict are correctly defined in self.filter
        if len(filter_dict.keys()) != len(self.filter.keys()):
            raise AxisError("Filter key not defined in Data1D.filter")
        for key in filter_dict:
            if key not in self.filter:
                raise AxisError("Filter key not defined in Data1D.filter")

        # Prepare filtering keys in correct order
        keys = self.check_filter()

        indices = []
        for i, value in enumerate(self.values):
            items = value.split(self.delimiter)
            nb_match = 0
            for j, item in enumerate(items):
                if item in filter_dict[keys[j]]:
                    nb_match += 1
            if nb_match == len(keys):
                indices.append(i)

        return indices
    from ....Functions.SciDataTool import AxisError


    def get_length(self, is_oneperiod=False, is_antiperiod=False, is_smallestperiod=False):
        """Returns the length of the axis taking symmetries into account.
        Parameters
        ----------
        self: Data1D
            a Data1D object
        is_oneperiod: bool
            return values on a single period
        is_antiperiod: bool
            return values on a semi period (only for antiperiodic signals)
        Returns
        -------
        Length of axis
        """
        N = len(self.values)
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
