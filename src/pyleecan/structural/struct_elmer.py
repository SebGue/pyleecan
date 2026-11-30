    # -*- coding: utf-8 -*-
    from os.path import join

    from ....Classes.ElmerResultsVTU import ElmerResultsVTU

    # TODO define "Results" dir, etc. in __init__


    def get_meshsolution(self, output):
        """Get and set the mesh data and solution data.

        Parameters
        ----------
        self : StructElmer
            a StructElmer object
        save_path: str
            Full path to folder in which the results are saved

        Returns
        -------
        success: bool
            Information if meshsolution could be created

        """
        # logger
        logger = self.get_logger()

        fea_path = self.get_path_save_fea(output)

        # if meshsoltion is not requested set meshsolution to None
        if not self.is_get_mesh or not self.is_save_FEA:
            logger.info("StructElmer: MeshSolution is not stored by request.")
            output.struct.meshsolution = None
            return False

        # setup Elmer result helper class
        ElmerVtu = ElmerResultsVTU()

        ElmerVtu.store_dict = {
            "displacement": {
                "name": "Displacement",
                "unit": "mm",
                "symbol": "disp",
                "norm": 1e-3,
            },
            "vonmises": {
                "name": "Von Mises Stress",
                "unit": "MPa",
                "symbol": "vonmises",
                "norm": 1e6,
            },
        }

        ElmerVtu.label = "Elmer Structural"
        ElmerVtu.file_path = join(fea_path, "Results", "case_t0001.vtu")

        output.struct.meshsolution = ElmerVtu.build_meshsolution()

        return True
    # -*- coding: utf-8 -*-

    from os import makedirs
    from os.path import join, exists

    # TODO improve path


    def get_path_save_fea(self, output):
        """Return the path to save the FEA simulation

        Parameters
        ----------
        self : MagFEMM
            a MagFEMM object
        output : Output
            an Output object

            Returns
        -------
        save_path: str
            Path to save the .fem file

        """
        path_res = output.get_path_result()

        save_dir = join(path_res, "Elmer_Elasticity")
        if not exists(save_dir):
            makedirs(save_dir)

        return save_dir
