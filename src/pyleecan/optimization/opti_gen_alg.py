"""Genetic algorithm class."""

from __future__ import annotations

from typing import Any, Callable

from pydantic import Field

from pyleecan.optimization.opti_solver import OptiSolver


class OptiGenAlg(OptiSolver):
    """Genetic algorithm class.

    Attributes
    ----------
    selector : function or None, default None
        Selector of the genetic algorithm
    crossover : function or None, default None
        Crossover of the genetic algorithm
    mutator : function or None, default None
        Mutator of the genetic algorithm
    p_cross : float, default 0.9, minimum 0, maximum 1
        Probability of crossover
    p_mutate : float, default 0.1, minimum 0, maximum 1
        Probability of mutation
    size_pop : int, default 40, minimum 1
        Size of the population
    nb_gen : int, default 100, minimum 1
        Number of generations
    """

    selector: Callable[..., Any] | None = None
    """Selector of the genetic algorithm"""
    crossover: Callable[..., Any] | None = None
    """Crossover of the genetic algorithm"""
    mutator: Callable[..., Any] | None = None
    """Mutator of the genetic algorithm"""
    p_cross: float = Field(default=0.9, ge=0, le=1)
    """Probability of crossover"""
    p_mutate: float = Field(default=0.1, ge=0, le=1)
    """Probability of mutation"""
    size_pop: int = Field(default=40, ge=1)
    """Size of the population"""
    nb_gen: int = Field(default=100, ge=1)
    """Number of generations"""
