    from .get_boundary_condition import get_boundary_condition
    from numpy import pi
    from ...Classes.Arc import Arc
    from ...Classes.Arc1 import Arc1
    from ...Classes.Arc2 import Arc2
    import cmath
    from ...Functions.labels import BOUNDARY_PROP_LAB

    tol = 1e-6


    def draw_surf_line(
        surf,
        mesh_dict,
        boundary_prop,
        model,
        gmsh_dict,
        nsurf,
        mesh_size,
    ):
        """Draw the lines of a surface and handles the Arc>180deg

        Parameters
        ----------
        surf : Surface
            Surface object to draw
        mesh_dict : dict
            Dictionary to enforce the mesh (key: line id, value:nb element)
        boundary_prop : dict
            Dictionary to set the Boundary conditions
        model : Object
            Gmsh model
        gmsh_dict: dict
            dictionary containing the main parameters of GMSH File
        nsurf : int
            Index of the surface to draw
        mesh_size: float
            Default mesh element size

        Returns
        -------
        None
        """
        for ii, line in enumerate(surf.get_lines()):
            n_elem = None if not mesh_dict else mesh_dict[str(ii)]
            n_elem = n_elem if n_elem is not None else 0
            bc_name = get_boundary_condition(line, boundary_prop)
            # Gmsh built-in engine does not allow arcs larger than 180deg
            # so arcs are split into two
            if isinstance(line, Arc) and abs(line.get_angle() * 180.0 / pi) >= 180.0:
                rot_dir = 1 if line.is_trigo_direction == True else -1
                arc1 = Arc1(
                    begin=line.get_begin(),
                    end=line.get_middle(),
                    radius=rot_dir * line.comp_radius(),
                    prop_dict=line.prop_dict,
                    is_trigo_direction=line.is_trigo_direction,
                )
                arc2 = Arc1(
                    begin=line.get_middle(),
                    end=line.get_end(),
                    radius=rot_dir * line.comp_radius(),
                    prop_dict=line.prop_dict,
                    is_trigo_direction=line.is_trigo_direction,
                )
                for arc in [arc1, arc2]:
                    _add_agline_to_dict(
                        gmodel=model,
                        line=arc,
                        d=gmsh_dict,
                        idx=nsurf,
                        mesh_size=mesh_size,
                        n_elements=n_elem,
                        bc=bc_name,
                    )
            elif isinstance(line, Arc) and (abs(line.get_angle() * 180.0 / pi) <= tol):
                # Don't draw anything, this is a circle and usually is repeated ?
                pass
            else:
                _add_agline_to_dict(
                    gmodel=model,
                    line=line,
                    d=gmsh_dict,
                    idx=nsurf,
                    mesh_size=mesh_size,
                    n_elements=n_elem,
                    bc=bc_name,
                )


    def _add_agline_to_dict(
        gmodel, line, d={}, idx=0, mesh_size=1e-2, n_elements=0, bc=None
    ):
        """Draw a new Air Gap line and add it to GMSH dictionary if it does not exist

        Parameters
        ----------
        gmodel : Object
            GMSH Model object
        line : Object
            Line Object
        d : Dictionary
            GMSH dictionary
        idx : int
            Surface index it belongs to
        mesh_size : float
            Points mesh size
        n_elements : int
            Number of elements on the line for meshing control
        bc : String
            Boundary condition name

        Returns
        -------
        None
        """

        # TO-DO: Allow repeated points for the rotor and stator sliding bands
        dlines = list()
        ltag = None
        btag, bx, by = _find_point_tag(d, line.get_begin())
        etag, ex, ey = _find_point_tag(d, line.get_end())
        if btag is None:
            btag = gmodel.occ.addPoint(bx, by, 0, meshSize=mesh_size, tag=-1)
        else:
            dlines.extend(_find_lines_from_point(d, btag))
        if etag is None:
            etag = gmodel.occ.addPoint(ex, ey, 0, meshSize=mesh_size, tag=-1)
        else:
            dlines.extend(_find_lines_from_point(d, etag))

        if line.prop_dict and BOUNDARY_PROP_LAB in line.prop_dict:
            line_label = line.prop_dict[BOUNDARY_PROP_LAB]
        else:
            line_label = None
        if isinstance(line, Arc):
            ctag, cx, cy = _find_point_tag(d, line.get_center())
            if ctag is None:
                ctag = gmodel.occ.addPoint(cx, cy, 0, meshSize=mesh_size, tag=-1)
            else:
                dlines.extend(_find_lines_from_point(d, ctag))
            if len(dlines) > 0:
                for iline in dlines:
                    p = _find_points_from_line(d, iline)
                    if p[0] == btag and p[1] == etag and p[2] == ctag:
                        ltag = iline
                        break
                    elif p[0] == etag and p[1] == btag and p[2] == ctag:
                        ltag = -iline
                        break
                    else:
                        pass
                if ltag is None:
                    ltag = gmodel.occ.addCircleArc(btag, ctag, etag, tag=-1)
                    if n_elements > 0:
                        gmodel.occ.synchronize()
                        gmodel.mesh.setTransfiniteCurve(ltag, n_elements + 1, "Progression")
            else:
                ltag = gmodel.occ.addCircleArc(btag, ctag, etag, tag=-1)
                if n_elements > 0:
                    gmodel.occ.synchronize()
                    gmodel.mesh.setTransfiniteCurve(ltag, n_elements + 1, "Progression")

            # To avoid fill the dictionary with repeated lines
            repeated = False
            for lvalues in d[idx].values():
                if type(lvalues) is not dict:
                    continue
                else:
                    if lvalues["tag"] == ltag:
                        repeated = True

            if not repeated:
                nline = len(d[idx]) - 2
                arc_angle = cmath.phase(complex(ex, ey)) - cmath.phase(complex(bx, by))
                d[idx].update(
                    {
                        nline: {
                            "tag": ltag,
                            "label": line_label,
                            "n_elements": n_elements,
                            "bc_name": bc,
                            "begin": {"tag": btag, "coord": complex(bx, by)},
                            "end": {"tag": etag, "coord": complex(ex, ey)},
                            "cent": {"tag": ctag, "coord": complex(cx, cy)},
                            "arc_angle": arc_angle,
                            "line_angle": None,
                        }
                    }
                )

        else:
            if len(dlines) > 0:
                for iline in dlines:
                    p = _find_points_from_line(d, iline)
                    if p[0] == btag and p[1] == etag:
                        ltag = iline
                        break
                    elif p[0] == etag and p[1] == btag:
                        ltag = -iline
                        break
                    else:
                        pass
                if ltag is None:
                    ltag = gmodel.occ.addLine(btag, etag, tag=-1)
                    if n_elements > 0:
                        gmodel.occ.synchronize()
                        gmodel.mesh.setTransfiniteCurve(ltag, n_elements + 1, "Progression")
            else:
                ltag = gmodel.occ.addLine(btag, etag, tag=-1)
                if n_elements > 0:
                    gmodel.occ.synchronize()
                    gmodel.mesh.setTransfiniteCurve(ltag, n_elements + 1, "Progression")

            # To avoid fill the dictionary with repeated lines
            repeated = False
            for lvalues in d[idx].values():
                if type(lvalues) is not dict:
                    continue
                else:
                    if lvalues["tag"] == ltag:
                        repeated = True

            if not repeated:
                nline = len(d[idx]) - 2
                line_angle = 0.5 * (
                    cmath.phase(complex(ex, ey)) + cmath.phase(complex(bx, by))
                )
                d[idx].update(
                    {
                        nline: {
                            "tag": ltag,
                            "label": line_label,
                            "n_elements": n_elements,
                            "bc_name": bc,
                            "begin": {"tag": btag, "coord": complex(bx, by)},
                            "end": {"tag": etag, "coord": complex(ex, ey)},
                            "arc_angle": None,
                            "line_angle": line_angle,
                        }
                    }
                )

        return None


    def _find_lines_from_point(d={}, ptag=-1):
        """Find lines that have the given point tag

        Parameters
        ----------
        d : Dictionary
            GMSH dictionary
        ptag : int
            point tag

        Returns
        -------
        ltag : int
            List of line tags
        """
        lines = list()
        for s_data in d.values():
            for lvalues in s_data.values():
                if type(lvalues) is not dict:
                    continue
                for pvalues in lvalues.values():
                    if type(pvalues) is not dict:
                        continue
                    if pvalues["tag"] == ptag:
                        lines.append(lvalues["tag"])
        return lines


    def _find_point_tag(d={}, p=complex(0.0, 0.0)):
        """Find a point in the GMSH dictionary

        Parameters
        ----------
        d : Dictionary
            GMSH dictionary
        p : Complex
            Point coordinates

        Returns
        -------
        tag : int
            Existing tag number or new one if it does not exist
        real : float
            Real coordinates of point
        imag : float
            Imaginary coordinates of point
        """
        tol = 1e-6
        for s_data in d.values():
            for lvalues in s_data.values():
                if type(lvalues) is not dict:
                    continue
                for pvalues in lvalues.values():
                    if type(pvalues) is not dict:
                        continue
                    if pvalues["tag"] is not None:
                        b = pvalues["coord"]
                        if abs(p.real - b.real) < tol and abs(p.imag - b.imag) < tol:
                            return pvalues["tag"], b.real, b.imag
        return None, p.real, p.imag


    def _find_points_from_line(d={}, ltag=-1):
        """Find points tag from existing lines

        Parameters
        ----------
        d : Dictionary
            GMSH dictionary
        ltag : int
            line tag

        Returns
        -------
        coord : float
            Coordinates of point if found
        """
        btag = None
        etag = None
        ctag = None
        for s_data in d.values():
            for lvalues in s_data.values():
                if type(lvalues) is not dict:
                    continue
                if lvalues["tag"] != ltag:
                    continue
                else:
                    for pid, pvalues in lvalues.items():
                        if type(pvalues) is not dict:
                            continue
                        if pid == "begin":
                            btag = pvalues["tag"]
                        elif pid == "end":
                            etag = pvalues["tag"]
                        elif pid == "cent":
                            ctag = pvalues["tag"]
                    break
        return [btag, etag, ctag]
    from os import replace
    from numpy import pi
    from ...Classes.Arc import Arc
    import sys
    import gmsh
    from os.path import splitext


    def gen_3D_mesh(
        lamination,
        save_path="Lamination.msh",
        sym=-1,
        mesh_size=5e-3,
        user_mesh_dict=None,
        is_rect=False,
        Nlayer=20,
        display=True,
    ):
        """Draw 3D mesh of the lamination
        Parameters
        ----------
        lamination: LamSlot
            Lamintation with slot to draw
        save_path: str
            Path to save the msh result file
        sym : int
            Number of symmetry to apply
        mesh_size : float
            Size of the mesh [m]
        user_mesh_dict : dict
            To enforce the number of elements on the lines
        is_rect : bool
            To use rectangular elements
        Nlayer : int
            Number of mesh layer on Z axis
        display : bool
            To display gmsh logs
        Returns
        -------
        None
        """
        # The defaut symmetry is Zs => We draw only one tooth
        if sym == -1:
            tooth_surf = lamination.slot.get_surface_tooth()
            Zs = lamination.get_Zs()
        else:
            tooth_surf = lamination.build_geometry(sym=sym)[0]
            Zs = sym

        # For readibility
        model = gmsh.model
        factory = model.geo
        L = lamination.L1  # Lamination length

        # Start a new model
        gmsh.initialize()

        gmsh.option.setNumber("General.Terminal", int(display))

        gmsh.option.setNumber("Geometry.CopyMeshingMethod", 1)
        model.add("Pyleecan")

        # Create all the points of the tooth
        NPoint = 0  # Number of point created
        for line in tooth_surf.get_lines():
            Z = line.get_begin()
            NPoint += 1
            factory.addPoint(Z.real, Z.imag, -L / 2, mesh_size, NPoint)

        # Draw all the lines of the tooth
        NLine = 0  # Number of line created
        for line in tooth_surf.get_lines():
            NLine += 1
            if NLine == len(tooth_surf.get_lines()):
                if isinstance(line, Arc):
                    Zc = line.get_center()
                    NPoint += 1
                    factory.addPoint(Zc.real, Zc.imag, -L / 2, mesh_size, NPoint)
                    factory.addCircleArc(NLine, NPoint - 1, 1, NLine)
                else:
                    factory.addLine(NLine, 1, NLine)
            else:
                if isinstance(line, Arc):
                    Zc = line.get_center()
                    NPoint += 1
                    factory.addPoint(Zc.real, Zc.imag, -L / 2, mesh_size, NPoint)
                    factory.addCircleArc(NLine, NPoint, NLine + 1, NLine)
                else:
                    factory.addLine(NLine, NLine + 1, NLine)

        # Create the Tooth surface
        gmsh.model.geo.addCurveLoop(list(range(1, NLine + 1)), 1)
        gmsh.model.geo.addPlaneSurface([1], 1)
        gmsh.model.addPhysicalGroup(2, [1], 1)
        gmsh.model.setPhysicalName(2, 1, "Tooth")

        # convert triangle mesh to rectangle mesh
        if is_rect:
            factory.mesh.setRecombine(2, 1)

        # Change the mesh size for each line
        if user_mesh_dict is not None:
            # Compute basic mesh_dict
            mesh_dict = tooth_surf.comp_mesh_dict(element_size=mesh_size)
            # Overwrite basic mesh dict with user one
            mesh_dict.update(user_mesh_dict)
            # Apply the number of element on each line of the surface
            for ii, line in enumerate(tooth_surf.get_lines()):
                factory.mesh.setTransfiniteCurve(
                    ii + 1, mesh_dict[str(ii)] + 1, "Progression"
                )

        # Copy/Rotate all the tooth to get the 2D lamination
        surf_list = [1]
        for ii in range(Zs):
            ov = factory.copy([(2, 1)])
            factory.rotate(ov, 0, 0, -L / 2, 0, 0, 1, (ii + 1) * 2 * pi / Zs)
            surf_list.append(ov[0][1])
        gmsh.model.addPhysicalGroup(2, surf_list, 2)
        gmsh.model.setPhysicalName(2, 2, "Lamination")

        # Extrude the lamination
        for surf in surf_list:
            if is_rect == True:
                ov = factory.extrude(
                    [(2, surf)], 0, 0, L, numElements=[Nlayer], recombine=True
                )
            else:
                ov = factory.extrude(
                    [(2, surf)], 0, 0, L, numElements=[Nlayer], recombine=False
                )
        model.addPhysicalGroup(3, list(range(1, Zs + 1)), 1)
        if lamination.is_stator:
            model.setPhysicalName(3, 1, "stator")
        else:
            model.setPhysicalName(3, 1, "rotor")

        # Generate the 3D mesh
        factory.synchronize()

        filename, file_extension = splitext(save_path)
        if file_extension == ".geo":
            gmsh.write(filename + ".geo_unrolled")
            replace(filename + ".geo_unrolled", filename + file_extension)
        else:
            gmsh.model.mesh.generate(3)
            gmsh.write(save_path)

        # Save and close

        gmsh.finalize()
