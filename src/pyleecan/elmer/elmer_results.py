    # -*- coding: utf-8 -*-


    def get_data(self):
        """Method to return the Elmer simulation results

        Parameters
        ----------
        self : ElmerResults
            An ElmerResults object

        Returns
        -------
        data : list
            list of data

        """
        # check if data are loaded
        if not self.data:
            self.load_data()

        # output data as SciDataTool data
        # TODO
    # -*- coding: utf-8 -*-


    def load_columns(self):
        """Method to load the names of the columns data of the Elmer simulation results

        Parameters
        ----------
        self : ElmerResults
            An ElmerResults object

        """
        pass
