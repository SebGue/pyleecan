    from pyleecan.Classes.Solution import Solution
    from typing import Hashable


    def __getitem__(self, label: Hashable) -> Solution:
        """Mimic dict behaviour

        Parameters
        ----------
        label : str
            label of the solution

        Returns
        -------
        Solution
            solution stored in solution_dict
        """
        try:
            return self.solution_dict[label]
        except KeyError:
            keys = list(self.keys())
            if keys:
                raise KeyError(
                    f'Wrong solution label "{label}", please use one of the following values: {keys}.'
                )
            else:
                raise KeyError(
                    f'Wrong solution label "{label}", the MeshSolution is empty.'
                )
    from typing import Iterator


    def __iter__(self) -> Iterator[str]:
        """Mimic dict behaviour"""
        return iter(self.solution_dict)
    from typing import Hashable
    from pyleecan.Classes.Solution import Solution


    def __setitem__(self, label: Hashable, solution: Solution) -> None:
        """Mimic dict behaviour self[__key] = __value"""
        if label in self.solution_dict:
            self.replace_solution(solution, label)
        else:
            self.add_solution(solution, label)
    from typing import Optional

    from pyleecan.Classes.Solution import Solution


    def add_solution(self, solution: Solution, label: Optional[str] = "") -> None:
        """Add a solution to its solution_dict

        Parameters
        ----------
        solution : Solution
            solution to add
        label : Optional[str], optional
            label of the solution, by default ""

        Raises
        ------
        ValueError
            The solution label must be unique
        """
        if not label:
            label = solution.label

        if label in self.keys():
            raise ValueError(f'A solution with label "{label}" is already in MeshSolution.')

        self.solution_dict[label] = solution
