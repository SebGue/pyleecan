    def get_periodicity(self):
        """Gives periodicity of the axis.
        Parameters
        ----------
        self: Data1D
            a Data1D object
        Returns
        -------
        per, is_antiper
        """

        per = 1
        is_antiper = False

        if "antiperiod" in self.symmetries:
            if self.symmetries["antiperiod"] > 1:
                per = self.symmetries["antiperiod"]
                is_antiper = True
        elif "period" in self.symmetries:
            if self.symmetries["period"] > 1:
                per = self.symmetries["period"]

        return (per, is_antiper)
    from importlib import import_module

    from numpy import array

    from ....Functions.SciDataTool import AxisError, NormError
    from ....Functions.SciDataTool.conversions import convert
    from ....Functions.SciDataTool.symmetries import rebuild_symmetries_axis


    def get_values(
        self,
        unit="SI",
        is_oneperiod=False,
        is_antiperiod=False,
        is_smallestperiod=False,
        normalization=None,
        operation=None,
        is_real=True,
        corr_unit=None,
        is_full=False,
    ):
        """Returns the vector 'axis' taking symmetries into account.
        Parameters
        ----------
        self: Data1D
            a Data1D object
        unit: str
            requested unit
        is_oneperiod: bool
            return values on a single period
        is_antiperiod: bool
            return values on a semi period (only for antiperiodic signals)
        is_smallestperiod: bool
            return values on smallest available period
        normalization: str
            name of normalization to use
        operation: str
            name of the operation (e.g. "freqs_to_time")

        Returns
        -------
        Vector of axis values
        """
        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.Norm_vector", fromlist=["Norm_vector"])
        Norm_vector = module.Norm_vector

        if unit != "SI" and unit != self.unit:
            if unit in self.normalizations and normalization is None:
                normalization = unit
                unit = "SI"

        values = self.values
        norm_vector = None

        # Ignore symmetries if fft axis
        if self.name == "freqs" or self.name == "wavenumber":
            is_smallestperiod = True

        # Rebuild symmetries
        if is_smallestperiod:
            pass
        elif is_antiperiod:
            if "antiperiod" in self.symmetries:
                pass
            else:
                raise AxisError("axis has no antiperiodicity")
        elif is_oneperiod:
            if "antiperiod" in self.symmetries:
                nper = self.symmetries["antiperiod"]
                self.symmetries["antiperiod"] = 2
                values = rebuild_symmetries_axis(values, self.symmetries)
                self.symmetries["antiperiod"] = nper
            elif "period" in self.symmetries:
                pass
            else:
                pass
        else:
            values = rebuild_symmetries_axis(values, self.symmetries)
            if (
                normalization is not None
                and normalization in self.normalizations
                and isinstance(self.normalizations[normalization], Norm_vector)
            ):
                norm_vector = self.normalizations[normalization].vector.copy()
                self.normalizations[normalization].vector = rebuild_symmetries_axis(
                    norm_vector, self.symmetries
                )

        # fft/ifft
        if operation is not None:
            module = import_module("pyleecan.Functions.SciDataTool.conversions")
            func = getattr(module, operation)  # Conversion function
            values = array(func(values, is_real=is_real))
            if is_full and (self.name == "freqs" or self.name == "wavenumber"):
                if "period" in self.symmetries:
                    if self.name != "time":
                        values = values * self.symmetries["period"]
                elif "antiperiod" in self.symmetries:
                    if self.name != "time":
                        values = values * self.symmetries["antiperiod"] / 2

        # Normalization
        if normalization is not None:
            if normalization in self.normalizations:
                if (
                    self.normalizations[normalization].unit == "SI"
                    or self.normalizations[normalization].unit == self.unit
                ):
                    # Axis is in the correct unit for the normalization
                    values = self.normalizations[normalization].normalize(values)
                else:
                    raise NormError("Normalization is not available in this unit")
            else:
                raise NormError("Normalization is not available")

        # Unit conversion
        if unit != "SI" and unit != self.unit:
            if corr_unit is not None:
                values = convert(values, corr_unit, unit)
            else:
                values = convert(values, self.unit, unit)

        if norm_vector is not None:
            self.normalizations[normalization].vector = norm_vector

        return values
    def has_period(self):
        """Indicates if an axis has symmetries.
        Parameters
        ----------
        self: Data1D
            a Data1D object
        Returns
        -------
        Boolean
        """
        answer = False

        if "antiperiod" in self.symmetries:
            if self.symmetries["antiperiod"] > 1:
                answer = True
        elif "period" in self.symmetries:
            if self.symmetries["period"] > 1:
                answer = True

        return answer
    from numpy import allclose, linspace


    def to_linspace(self):
        """Tests if values are a linspace and returns a DataLinspace (or Data1D if not possible)
        Parameters
        ----------
        self: Data1D
            a Data1D object
        Returns
        -------
        DataLinspace or Data1D
        """

        # Dynamic import to avoid loop
        module = __import__("pyleecan.Classes.DataLinspace", fromlist=["DataLinspace"])
        DataLinspace = module.DataLinspace

        values = self.values
        number = values.size

        if (
            number > 1
            and values.dtype.kind not in {"U", "S"}
            and allclose(
                values,
                linspace(values[0], values[-1], number, endpoint=True),
                rtol=1e-5,
                atol=1e-8,
                equal_nan=False,
            )
        ):
            New_axis = DataLinspace(
                initial=values[0],
                final=values[-1],
                number=number,
                include_endpoint=True,
                name=self.name,
                unit=self.unit,
                symmetries=self.symmetries,
                normalizations=self.normalizations.copy(),
                is_components=self.is_components,
                symbol=self.symbol,
            )
        else:
            New_axis = self.copy()

        return New_axis
