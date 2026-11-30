    # -*- coding: utf-8 -*-

    from .....Methods.Output.Output.getter import GetOutError
    from .....Classes.OutGeoLam import OutGeoLam


    def get_BH_rotor(self):
        """Return the B(H) curve of the rotor material

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        # Already available => Return
        if (
            self.geo is not None
            and self.geo.rotor is not None
            and self.geo.rotor.BH_curve is not None
        ):
            return self.geo.rotor.BH_curve

        # Check if possible to get the BH curve
        if (
            self.simu is None
            or self.simu.machine is None
            or self.simu.machine.rotor is None
            or self.simu.machine.rotor.mat_type is None
        ):
            raise GetOutError(
                "Output.simu.machine.rotor.mat_type is not Set, can't get the B(H) curve"
            )
        mat_type = self.simu.machine.rotor.mat_type
        if mat_type.mag is None:
            raise GetOutError("rotor materials magnetic property is not set")

        # Compute and store the BH curve
        BH = mat_type.mag.get_BH()
        if self.geo.rotor is None:
            self.geo.rotor = OutGeoLam()
            self.geo.rotor._set_None()
        self.geo.rotor.BH_curve = BH

        return BH


    class BHShapeError(Exception):
        """Raised when the BH curve has not the expected shape"""

        pass
    # -*- coding: utf-8 -*-

    from .....Methods.Output.Output.getter import GetOutError
    from .....Classes.OutGeoLam import OutGeoLam


    def get_BH_stator(self):
        """Return the B(H) curve of the stator material

        Parameters
        ----------
        self : Output
            an Output object

        Returns
        -------
        BH: numpy.ndarray
            B(H) values (two colums matrix: H and B(H))

        """

        # Already available => Return
        if (
            self.geo is not None
            and self.geo.stator is not None
            and self.geo.stator.BH_curve is not None
        ):
            return self.geo.stator.BH_curve

        # Check if possible to get the BH curve
        if (
            self.simu is None
            or self.simu.machine is None
            or self.simu.machine.stator is None
            or self.simu.machine.stator.mat_type is None
        ):
            raise GetOutError(
                "Output.simu.machine.stator.mat_type is not Set, can't get the B(H) curve"
            )
        mat_type = self.simu.machine.stator.mat_type
        if mat_type.mag is None:
            raise GetOutError("stator materials magnetic property is not set")

        # Compute and store the BH curve
        BH = mat_type.mag.get_BH()
        if self.geo.stator is None:
            self.geo.stator = OutGeoLam()
            self.geo.stator._set_None()
        self.geo.stator.BH_curve = BH

        return BH


    class BHShapeError(Exception):
        """Raised when the BH curve has not the expected shape"""

        pass
    def get_data_from_str(self, data_str):
        """Return the data object corresponding to the data str

        Parameters
        ----------
        self : Output
            an Output object
        data_str : string
            a string corresponding to a data object

        Returns
        -------
        data : Data
            a Data object

        """

        # Get Data object names
        phys = getattr(self, data_str.split(".")[0])
        if "get_" in data_str.split(".")[1]:  # get method
            if "[" in data_str.split(".")[1]:  # dict
                d = getattr(phys, data_str.split(".")[1].split("[")[0])()
                data = d[data_str.split("[")[1].rstrip("]")]
            else:
                data = getattr(phys, data_str.split(".")[1])()
        elif "[" in data_str.split(".")[1]:  # dict
            d = getattr(phys, data_str.split(".")[1].split("[")[0])
            data = d[data_str.split(".")[1].split("[")[1].rstrip("]")]
        else:
            data = getattr(phys, data_str.split(".")[1])

        # If dict with no specified key -> take first key
        if isinstance(data, dict):
            data2 = data[list(data.keys())[0]]
        else:
            data2 = data

        return data2
    from .....Functions.Plot import fft_dict


    def get_fund_harm(self, data):
        """Return the fundamental harmonic of the physical quantity in the data object

        Parameters
        ----------
        self : Output
            an Output object
        data : Data
            a Data object

        Returns
        -------
        fund_harm: dict
            Dict containing axis name as key and frequency/order/wavenumber of fundamental harmonic as value

        """

        if data.symbol in ["B", "AGSF", "Is", "Phi_{wind}"]:
            # Init output dict
            fund_harm = dict()

            axes_list = data.get_axes()

            # Get machine pole pair number
            p = self.simu.machine.get_pole_pair_number()

            # Get electrical fundamental frequency
            f_elec = self.elec.OP.get_felec()

            # Loop on axes to express the fundamental harmonic of the Data object
            # including normalizations
            for axe in axes_list:
                # Init fundamental value to None for current axis
                coeff = None
                is_match = False

                # Search if the current axis in SciDataTool axis dictionary
                if axe.name in fft_dict.keys():
                    # If yes, find the axis name of the fft
                    axe_fft = fft_dict[axe.name]
                    is_match = True
                elif axe.name in fft_dict.values():
                    axe_fft = axe.name
                    is_match = True

                if is_match:
                    # Assign fundamental value depending on axis name
                    if axe_fft == "freqs":
                        coeff = f_elec
                        axe_fft = "frequency"
                    elif axe_fft == "wavenumber":
                        coeff = p

                    # Add in fund_harm dict the values with different normalizations
                    if coeff is not None:
                        # Assign fundamental value depending on physical quantity
                        if data.symbol == "AGSF":
                            coeff = 2 * coeff
                        # Store value in dict
                        fund_harm[axe_fft] = coeff

                        # Add also normalizations in dict
                        for key, norm in axe.normalizations.items():
                            fund_harm[key] = norm.normalize(fund_harm[axe_fft])

        # Cannot calculate dict of fundamental harmonic values
        else:
            fund_harm = None

        return fund_harm
