from __future__ import annotations

from ._typing import InitialValues, Observers, Solver, SolverSpec, Structures, Targets, Time, Volume, core
# Keep the historical imports from this module available to callers.
from ..extra import unit as unit
from . import viz as viz
from .decorator import get_model as get_model, reset_model as reset_model
from .session import (
    Result, ResultList, Session, get_factory as get_factory, get_shape as get_shape,
    load_world as load_world, number_observer as number_observer,
)


def run_simulation(
        t: Time, y0: InitialValues | None = None, volume: Volume = 1.0,
        model: core.Model | None = None, solver: Solver = 'ode', ndiv: int | None = None,
        species_list: Targets | None = None, structures: Structures | None = None,
        observers: Observers = (), rndseed: int | None = None,
) -> Result:
    """Run a simulation and return its world and observers.

    Parameters
    ----------
    t : array or Real
        A duration or an iterable of observation times.
    y0 : dict
        Initial condition.
    volume : Real or Real3, optional
        A size of the simulation volume.
    model : Model, optional
        The model to use. By default, use the current model declarations.
    solver : str, tuple or Factory, optional
        Solver type. Choose one from 'ode', 'gillespie', 'spatiocyte', 'meso',
        'bd', 'egfrd', and 'sgfrd'. Default is 'ode'.
        When tuple is given, the first value must be str as explained above.
        All the rest is used as arguments for the corresponding factory class.
    ndiv : int, optional
        The number of intervals, ignored for explicit observation times.
        By default the ODE solver uses 100 intervals. Other solvers log all steps.
    species_list : list of str, optional
        A list of names of Species observed. If None, log all.
        Default is None.
    structures : dict, optional
        A dictionary which gives pairs of a name and shape of structures.
        Not fully supported yet.
    observers : Observer or list, optional
        A list of extra observer references.
    rndseed : int, optional
        A random seed for a simulation.

    Returns
    -------
    result : Result

    """
    session = Session(model=model, y0=y0, structures=structures, volume=volume)
    return session.run(
        t, solver=solver, rndseed=rndseed, ndiv=ndiv, species_list=species_list, observers=observers)

def ensemble_simulations(
        t: Time, y0: InitialValues | None = None, volume: Volume = 1.0,
        model: core.Model | None = None, solver: SolverSpec = 'ode', ndiv: int | None = None,
        species_list: Targets | None = None, structures: Structures | None = None,
        observers: Observers = (), rndseed: bytes | None = None,
        repeat: int = 1, method: str | None = None, **kwargs,
) -> ResultList:
    """
    Run simulations multiple times and return its ensemble.
    Arguments are almost same with ``ecell4.util.simulation.run_simulation``.

    Parameters
    ----------
    solver : str or tuple, optional
        Use a solver name or a tuple of factory arguments. Native factories
        cannot be copied or serialized with ensemble jobs.
    rndseed : bytes, optional
        One seed per run, as returned by ecell4.extra.ensemble.genseeds(repeat).
    repeat : int, optional
        A number of runs. Default is 1.
    method : str, optional
        The way for running multiple jobs.
        Choose one from 'serial', 'multiprocessing', 'sge', 'slurm', 'azure'.
        Default is None, which works as 'serial'.
    **kwargs : dict, optional
        Optional keyword arguments are passed through to `run_serial`,
        `run_sge`, or `run_multiprocessing`.
        See each function for more details.

    Returns
    -------
    value : ResultList

    See Also
    --------
    ecell4.util.simulation.run_simulation
    ecell4.extra.ensemble.run_serial
    ecell4.extra.ensemble.run_sge
    ecell4.extra.ensemble.run_slurm
    ecell4.extra.ensemble.run_multiprocessing
    ecell4.extra.ensemble.run_azure

    """
    session = Session(model=model, y0=y0, structures=structures, volume=volume)
    return session.ensemble(
        t, solver=solver, rndseed=rndseed, ndiv=ndiv, species_list=species_list, observers=observers,
        repeat=repeat, method=method, **kwargs)
