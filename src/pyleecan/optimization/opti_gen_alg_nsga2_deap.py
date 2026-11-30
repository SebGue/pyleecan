    import random

    from deap.tools import cxOnePoint


    def cross(self, indiv1, indiv2):
        """Perform the crossover (One crossover by default)

        Parameters
        ----------
        self : OptiGenNsga2Deap
            Optimization solver

        indiv1 : individual
            first individual to modify
        indiv2 : individual
            second individual to modify

        Returns
        -------
        is_cross : bool
            True if the crossover append
        """

        if random.random() < self.p_cross:
            if self.crossover == None:
                if cxOnePoint == None:
                    raise ImportError("deap module is needed.")
                else:
                    cxOnePoint(indiv1, indiv2)
            else:
                self.crossover(indiv1, indiv2)

            return True
        else:
            return False
    # -*- coding: utf-8 -*-
    from ....Classes.Output import Output
    from deap import base, creator, tools


    def delete_toolbox(self):
        """OptiGenAlgNsga2Deap method to delete DEAP toolbox
        Parameters
        ----------
        self : OptiGenAlgNsga2Deap
        """

        # Delete toolbox
        self.toolbox = None

        # Delete creator classes
        del creator.FitnessMin
        del creator.Individual
