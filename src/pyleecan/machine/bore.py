    import numpy as np


    def comp_Rmax(self):
        """Compute the maximum radius of the Bore shape

        Parameters
        ----------
        self : Bore
            A Bore object

        Returns
        -------
        Rmax : float
            Maximum radius of the Bore shape [m]
        """

        line_list = self.get_bore_line()
        point_list = list()

        for line in line_list:
            point_list.extend(line.discretize(100))

        return np.max(np.abs(np.array(point_list)))
    import numpy as np


    def comp_Rmin(self):
        """Compute the minimum radius of the Bore shape

        Parameters
        ----------
        self : Bore
            A Bore object

        Returns
        -------
        Rmin : float
            Minimum radius of the Bore shape
        """

        line_list = self.get_bore_line()
        point_list = list()

        for line in line_list:
            point_list.extend(line.discretize(100))

        return np.min(np.abs(np.array(point_list)))
    def comp_surface(self):
        """Returns the area of the shape

        Parameters
        ----------
        self : Bore
            A Bore object

        Returns
        -------
        Sbore : float
            Area of the bore
        """

        return self.get_surface().comp_surface()
    from ....Classes.SurfLine import SurfLine


    def get_surface(self):
        """Returns the bore shape as a Surface object

        Parameters
        ----------
        self : Bore
            A Bore object

        Returns
        -------
        Sbore : Surface
            Surface object to draw the bore
        """

        line_list = self.get_bore_line()

        return SurfLine(line_list=line_list, point_ref=0, label="Bore")
