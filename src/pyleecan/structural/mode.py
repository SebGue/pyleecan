    # -*- coding: utf-8 -*-

    from ....Functions.Structural.conversions import cart2pol


    def get_shape_pol(self):
        """Return the mode shape in cartesian coordinates.

        Parameters
        ----------
        self : Mode
            a Mode object

        Returns
        -------
        shape : ndarray
            ndarray of the shape (Nnodes*Ndof)
        """

        if self.shape_pol is not None and self.shape_pol.size != 0:
            return self.shape_pol
        else:
            shape_xyz = self.shape_xyz
            points = self.parent.mesh.get_points()
            return cart2pol(shape_xyz, points)
    # -*- coding: utf-8 -*-

    from ....Functions.Structural.conversions import pol2cart


    def get_shape_xyz(self):
        """Return the mode shape in cartesian coordinates.

        Parameters
        ----------
        self : Mode
            a Mode object

        Returns
        -------
        shape : ndarray
            ndarray of the shape (Nnodes*Ndof)
        """

        if self.shape_xyz is not None and self.shape_xyz.size != 0:
            return self.shape_xyz
        else:
            shape_pol = self.shape_pol
            points = self.parent.mesh.get_points()
            return pol2cart(shape_pol, points)
    # -*- coding: utf-8 -*-

    from numpy import max as np_max, min as np_min


    def plot(self, i):
        """Return the pyvista mesh object.

        Parameters
        ----------
        self : Mode
            a Mode object
        i : int
            index of the mode to plot

        Returns
        -------
        mesh : pyvista.core.pointset.StructuredGrid
            a pyvista StructuredGrid object
        """

        radial_shape = self.get_shape_pol()[:, 0]
        clim = [np_min(radial_shape), np_max(radial_shape)]
        self.parent.mesh.plot_contour(
            radial_shape, field_name="Radial displacement", clim=clim
        )
    # -*- coding: utf-8 -*-

    from numpy import max as np_max, min as np_min


    def plot_animated(self, i):
        """Return the pyvista mesh object.

        Parameters
        ----------
        self : Mode
            a Mode object
        i : int
            index of the mode to plot

        Returns
        -------
        mesh : pyvista.core.pointset.StructuredGrid
            a pyvista StructuredGrid object
        """

        radial_shape = self.get_shape_pol()[:, 0]
        shape_xyz = self.get_shape_xyz()
        clim = [np_min(radial_shape), np_max(radial_shape)]
        self.parent.mesh.plot_deformation_animated(
            shape_xyz,
            radial_shape,
            factor=0.05,
            field_name="Radial displacement",
            clim=clim,
        )
