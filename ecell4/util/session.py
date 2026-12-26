from __future__ import annotations

import warnings
import numbers
import tempfile
import os
from collections.abc import Callable, Iterable, Iterator, Sequence
from typing import TYPE_CHECKING, TypeAlias, TypedDict, TypeVar, overload

import ecell4_base

from ._typing import (
    InitialValues, NumberObserver, Observers, ObserverTuple, Solver, SolverFactory, SolverSpec,
    Structures, Targets, Time, Volume, World, core,
)
from .decorator import get_model
from ..extra import unit


if TYPE_CHECKING:
    import numpy
    import pandas
    from numpy.typing import DTypeLike, NDArray

    _Scalar = TypeVar("_Scalar", bound=numpy.generic)
    _ResultData: TypeAlias = list[list[float]] | NDArray[numpy.float64]


def load_world(filename: str) -> World:
    """
    Load a world from the given HDF5 filename.
    The return type is determined by ``ecell4_base.core.load_version_information``.

    Parameters
    ----------
    filename : str
        A HDF5 filename.

    Returns
    -------
    w : World
        Return one from ``BDWorld``, ``EGFRDWorld``, ``MesoscopicWorld``,
        ``ODEWorld``, ``GillespieWorld``, ``SpatiocyteWorld`` and ``SGFRDWorld``.

    """
    vinfo = ecell4_base.core.load_version_information(filename)
    if vinfo.startswith("ecell4-bd"):
        return ecell4_base.bd.World(filename)
    elif vinfo.startswith("ecell4-egfrd"):
        return ecell4_base.egfrd.World(filename)
    elif vinfo.startswith("ecell4-meso"):
        return ecell4_base.meso.World(filename)
    elif vinfo.startswith("ecell4-ode"):
        return ecell4_base.ode.World(filename)
    elif vinfo.startswith("ecell4-gillespie"):
        return ecell4_base.gillespie.World(filename)
    elif vinfo.startswith("ecell4-spatiocyte"):
        return ecell4_base.spatiocyte.World(filename)
    elif vinfo.startswith("ecell4-sgfrd"):
        return ecell4_base.sgfrd.World(filename)
    elif vinfo == "":
        raise RuntimeError("No version information was found in [{0}]".format(filename))
    raise RuntimeError("Unknown version information [{0}]".format(vinfo))

def get_factory(solver: str, *args: object) -> SolverFactory:
    factories: dict[str, Callable[..., SolverFactory]] = {
        "ode": ecell4_base.ode.Factory,
        "gillespie": ecell4_base.gillespie.Factory,
        "spatiocyte": ecell4_base.spatiocyte.Factory,
        "meso": ecell4_base.meso.Factory,
        "bd": ecell4_base.bd.Factory,
        "egfrd": ecell4_base.egfrd.Factory,
        "sgfrd": ecell4_base.sgfrd.Factory,
    }
    if solver in factories:
        return factories[solver](*args)
    else:
        raise ValueError(
            'unknown solver name was given: ' + repr(solver)
            + '. use ode, gillespie, spatiocyte, meso, bd, egfrd or sgfrd')

def get_shape(shape: str, *args: object) -> core.Shape:
    if not isinstance(shape, str):
        raise ValueError("Invalid shape was given [{}]. This must be 'str'".format(repr(shape)))

    shape = shape.lower()
    shape_map: dict[str, Callable[..., core.Shape]] = {
        'aabb': ecell4_base.core.AABB,
        # 'affinetransformation': ecell4_base.core.AffineTransformation,
        'cylinder': ecell4_base.core.Cylinder,
        'cylindricalsurface': ecell4_base.core.CylindricalSurface,
        'meshsurface': ecell4_base.core.MeshSurface,
        'planarsurface': ecell4_base.core.PlanarSurface,
        'rod': ecell4_base.core.Rod,
        'rodsurface': ecell4_base.core.RodSurface,
        'sphere': ecell4_base.core.Sphere,
        'sphericalsurface': ecell4_base.core.SphericalSurface,
        # 'complement': ecell4_base.core.Complement,
        # 'union': ecell4_base.core.Union,
        }
    if shape in shape_map:
        values = [
            value.to_base_units().magnitude if isinstance(value, unit._Quantity) else value
            for value in args]
        return shape_map[shape](*values)
    else:
        raise ValueError(
            'unknown shape type was given: ' + repr(shape)
            + '. use {}'.format(', '.join(sorted(shape_map.keys()))))

def get_value(obj, type_and_dim: Iterable[tuple[type, str]] | None = None):
    if unit.HAS_PINT and isinstance(obj, unit._Quantity):
        if type_and_dim is None:
            return obj.to_base_units().magnitude
        for typeinfo, dim in type_and_dim:
            if isinstance(obj.magnitude, typeinfo) and obj.check(dim):
                return obj.to_base_units().magnitude
        else:
            raise TypeError('The given value [{}] has wrong type or dimension.'.format(repr(obj)))
    elif isinstance(obj, (ecell4_base.core.Quantity_Real, ecell4_base.core.Quantity_Integer)):
        return get_value(obj.magnitude, type_and_dim)

    if type_and_dim is not None:
        for typeinfo, dim in type_and_dim:
            if isinstance(obj, typeinfo):
                break
        else:
            raise TypeError('The given value [{}] has wrong type or dimension.'.format(repr(obj)))
    return obj

@overload
def number_observer(t: None = None, targets: Targets | None = None) -> core.NumberObserver: ...


@overload
def number_observer(t: float, targets: Targets | None = None) -> core.FixedIntervalNumberObserver: ...


@overload
def number_observer(t: Iterable[float], targets: Targets | None = None) -> core.TimingNumberObserver: ...


def number_observer(
        t: float | Iterable[float] | None = None, targets: Targets | None = None,
) -> NumberObserver:
    """
    Return a number observer. If t is None, return NumberObserver. If t is a number,
    return FixedIntervalNumberObserver. If t is an iterable (a list of numbers), return
    TimingNumberObserver.

    Parameters
    ----------
    t : float, list or tuple, optional. default None
        A timing of the observation. See above.
    targets : list or tuple, optional. default None
        A list of strings suggesting Species observed.

    Returns
    -------
    obs : NumberObserver, FixedIntervalNumberObserver or TimingNumberObserver
    """
    from ecell4_base.core import FixedIntervalNumberObserver, NumberObserver, TimingNumberObserver

    if t is None:
        return NumberObserver() if targets is None else NumberObserver(targets)
    if isinstance(t, numbers.Real):
        t = float(t)
        if targets is None:
            return FixedIntervalNumberObserver(t)
        return FixedIntervalNumberObserver(t, targets)
    if isinstance(t, Iterable):
        times = t if isinstance(t, (list, tuple)) else list(t)
        if targets is None:
            return TimingNumberObserver(times)
        return TimingNumberObserver(times, targets)
    raise TypeError("An invalid type was given. Either number or iterable is required.")


class _Job(TypedDict):
    session: Session
    t: Time
    solver: SolverSpec
    myseed: bytes
    ndiv: int | None
    species_list: Targets | None
    observers: Observers


def singlerun(job: "_Job", job_id: int, task_id: int) -> "Result":
    from ecell4.extra.ensemble import getseed

    return job['session'].run(
        job['t'], solver=job['solver'], rndseed=getseed(job['myseed'], task_id),
        ndiv=job['ndiv'], species_list=job['species_list'], observers=job['observers'],
    )


class Result(object):

    def __init__(self, world: World, observers: ObserverTuple) -> None:
        self.world = world
        self.observers = observers

    @property
    def observer(self) -> NumberObserver:
        return self.observers[0]

    # @property
    # def y0(self):
    #     return [(sp.serial(), self.world.get_value_exact(sp)) for sp in self.world.list_species()]

    # @property
    # def volume(self):
    #     return self.world.edge_lengths()

    def data(self) -> list[list[float]]:
        return self.observer.data()

    def targets(self) -> list[core.Species]:
        return self.observer.targets()

    def species_list(self) -> list[str]:
        return [sp.serial() for sp in self.observer.targets()]

    def plot(self, *args, **kwargs) -> None:
        from ..plotting import plot_number_observer
        plot_number_observer(self.observer, *args, **kwargs)

    @overload
    def as_array(self, dtype: None = None, **kwargs) -> NDArray[numpy.float64]: ...

    @overload
    def as_array(self, dtype: type[_Scalar] | numpy.dtype[_Scalar], **kwargs) -> NDArray[_Scalar]: ...

    @overload
    def as_array(self, dtype: DTypeLike, **kwargs) -> NDArray: ...

    def as_array(self, *args, **kwargs) -> NDArray:
        """Require numpy"""
        import numpy
        return numpy.array(self.observer.data(), *args, **kwargs)

    def as_df(self) -> pandas.DataFrame:
        """See as_dataframe."""
        return self.as_dataframe()

    def as_dataframe(self) -> pandas.DataFrame:
        """Require pandas"""
        import pandas
        return pandas.DataFrame(data=self.data(), columns=['t'] + self.species_list())

    def __getstate__(self) -> tuple[bytes, ObserverTuple]:
        fd, tmpfile = tempfile.mkstemp()
        os.close(fd)
        try:
            self.world.save(tmpfile)
            with open(tmpfile, 'rb') as fp:
                world = fp.read()
        finally:
            os.remove(tmpfile)
        return (world, self.observers)

    def __setstate__(self, state: tuple[bytes, ObserverTuple]) -> None:
        if len(state) != 2:
            raise ValueError("Invalid state!")
        fd, tmpfile = tempfile.mkstemp()
        try:
            with os.fdopen(fd, 'wb') as fp:
                fp.write(state[0])
            world = load_world(tmpfile)
        finally:
            os.remove(tmpfile)
        self.world = world
        self.observers = state[1]

    def _ipython_display_(self) -> None:
        """
        Displays the object as a side effect.
        https://ipython.readthedocs.io/en/stable/config/integrating.html

        """
        self.plot()

class ResultList(Sequence[Result]):

    def __init__(self, items: Sequence[Result]) -> None:
        for item in items:
            if not isinstance(item, Result):
                raise ValueError("The item must be a Result object [{}].".format(repr(item)))
        self.__items = items
        self.__initialize()

    def __initialize(self) -> None:
        self.__data: _ResultData = []
        self.__err: _ResultData = []
        self.__targets: list[core.Species] = []

        if len(self.__items) == 0:
            warnings.warn("No item was given.")
            return
        elif len(self.__items) == 1:
            warnings.warn("Only one item was given.")
            self.__data = self.__items[0].data()
            self.__err = []
            self.__targets = self.__items[0].targets()
            return

        import numpy
        t = self.__items[0].as_array(numpy.float64).T[0]
        if len(t) == 0:
            warnings.warn("No data was given.")
            return

        data = []
        for item in self.__items:
            data_ = item.as_array(numpy.float64).T[1: ]
            if data_.shape[1] != len(t):
                warnings.warn("Invalid state. The length of data varies [{} != {}].".format(len(t), data_.shape[1]))
                return
            data.append(data_)

        self.__targets = self.__items[0].targets()
        self.__data = numpy.vstack([t, numpy.average(data, axis=0)]).T
        self.__err = numpy.vstack([t, numpy.std(data, axis=0)]).T

    def data(self) -> _ResultData:
        return self.__data

    def error(self) -> _ResultData:
        return self.__err

    def targets(self) -> list[core.Species]:
        return self.__targets

    def species_list(self) -> list[str]:
        return [sp.serial() for sp in self.__targets]

    def plot(self, *args, **kwargs) -> None:
        from ..plotting import plot_number_observer
        plot_number_observer(self, *args, **kwargs)

    # def as_array(self):
    #     """Require numpy"""
    #     import numpy
    #     return numpy.array(self.observer.data())

    # def as_df(self):
    #     """See as_dataframe."""
    #     return self.as_dataframe()

    # def as_dataframe(self):
    #     """Require pandas"""
    #     import pandas
    #     return pandas.DataFrame(data=self.data(), columns=['t'] + self.species_list())

    def __getstate__(self) -> tuple[Sequence[Result]]:
        return (self.__items, )

    def __setstate__(self, state: tuple[Sequence[Result]]) -> None:
        if len(state) != 1:
            raise ValueError("Invalid state!")
        self.__items = state[0]
        self.__initialize()

    def _ipython_display_(self) -> None:
        """
        Displays the object as a side effect.
        https://ipython.readthedocs.io/en/stable/config/integrating.html

        """
        self.plot()

    def __len__(self) -> int:
        return len(self.__items)

    def __iter__(self) -> Iterator[Result]:
        return iter(self.__items)

    @overload
    def __getitem__(self, key: int) -> Result: ...

    @overload
    def __getitem__(self, key: slice) -> Sequence[Result]: ...

    def __getitem__(self, key: int | slice) -> Result | Sequence[Result]:
        return self.__items[key]

class Session(object):

    def __init__(
            self, model: core.Model | None = None, y0: InitialValues | None = None,
            structures: Structures | None = None, volume: Volume = 1.0,
    ) -> None:
        """
        Constructor

        Parameters
        ----------
        model : Model, optional
        y0 : dict
            Initial condition.
        structures : dict, optional
            A dictionary which gives pairs of a name and shape of structures.
            Not fully supported yet.
        volume : Real or Real3, optional
            A size of the simulation volume.
            1.0 as default.

        """
        self.model = model or get_model()

        self.y0: dict[str, float] = {}
        if y0 is not None:
            for key, value in y0.items():
                self.y0[key] = get_value(value, ((numbers.Real, '[substance]'), ))

        self.structures = dict(structures) if structures is not None else {}
        self.volume: float | core.Real3 = get_value(
            volume, ((numbers.Real, '[volume]'), (core.Real3, '[length]'))
        )

    def run(
            self, t: Time, solver: Solver = 'ode', rndseed: int | None = None,
            ndiv: int | None = None, species_list: Targets | None = None,
            observers: Observers = (),
    ) -> Result:
        """Run a simulation with the given model and return the result

        Parameters
        ----------
        t : array or Real
            A duration or an iterable of observation times.
        solver : str, tuple or Factory, optional
            Solver type. Choose one from 'ode', 'gillespie', 'spatiocyte', 'meso',
            'bd', 'egfrd' and 'sgfrd'. Default is 'ode'.
            When tuple is given, the first value must be str as explained above.
            All the rest is used as arguments for the corresponding factory class.
        rndseed : int, optional
            A random seed for a simulation.
        ndiv : int, optional
            The number of intervals, ignored for explicit observation times.
            By default the ODE solver uses 100 intervals. Other solvers log all steps.
        species_list : list of str, optional
            A list of names of Species observed. If None, log all.
            Default is None.
        observers : Observer or list, optional
            A list of extra observer references.

        Returns
        -------
        ret : Result
            The result object

        """
        times = get_value(t, ((numbers.Real, '[time]'), (Iterable, '[time]')))

        if isinstance(solver, str):
            f = get_factory(solver)
        elif isinstance(solver, Iterable):
            name, *args = solver
            if not isinstance(name, str):
                raise ValueError("The first solver argument must be a name.")
            f = get_factory(name, *args)
        else:
            f = solver  # solver is a Factory

        if rndseed is not None:
            f = f.rng(ecell4_base.core.GSLRandomNumberGenerator(rndseed))

        w = f.world(self.volume)

        if not isinstance(w, ecell4_base.ode.ODEWorld):
            w.bind_to(self.model)

        for name, shape in self.structures.items():
            add_structure = getattr(w, "add_structure", None)
            if add_structure is None:
                raise ValueError("The selected solver does not support structures.")
            if isinstance(shape, str):
                shape = get_shape(shape)
            elif isinstance(shape, Iterable):
                kind, *args = shape
                if not isinstance(kind, str):
                    raise ValueError("The first shape argument must be a name.")
                shape = get_shape(kind, *args)
            add_structure(ecell4_base.core.Species(name), shape)

        #XXX: y0 may accept [concentration].
        if isinstance(w, ecell4_base.ode.ODEWorld):
            for serial, n in self.y0.items():
                w.set_value(ecell4_base.core.format_species(ecell4_base.core.Species(serial)), n)
        else:
            for serial, n in self.y0.items():
                w.add_molecules(ecell4_base.core.format_species(ecell4_base.core.Species(serial)), int(n))

        if isinstance(w, ecell4_base.ode.ODEWorld):
            ndiv = ndiv or 100

        if isinstance(times, Iterable):
            points = times if isinstance(times, (list, tuple)) else list(times)
            if not points:
                raise ValueError("At least one time point is required.")
            upto = points[-1]
            obs = number_observer(points, species_list)
        elif ndiv is not None:
            upto = times
            assert isinstance(ndiv, numbers.Integral) and int(ndiv) > 0
            points = [float(upto) * i / ndiv for i in range(ndiv + 1)]
            obs = number_observer(points, species_list)
        else:
            upto = times
            obs = number_observer(None, species_list)

        if not isinstance(observers, Iterable):
            observers = (observers, )
        all_observers = (obs, ) + tuple(observers)

        if isinstance(f, ecell4_base.ode.ODEFactory) and not self.model.is_static():
            warnings.warn("The ODE solver requires a `NetworkModel`. Use `expand`.")
            model = self.model.expand(w.list_species())
        else:
            model = self.model

        sim = f.simulator(w, model)
        sim.run(upto, all_observers)

        return Result(w, all_observers)

    def ensemble(
            self, t: Time, solver: SolverSpec = 'ode', rndseed: bytes | None = None,
            ndiv: int | None = None, species_list: Targets | None = None,
            observers: Observers = (), repeat: int = 1, method: str | None = None, **kwargs,
    ) -> ResultList:
        """
        Run simulations multiple times and return its ensemble.
        Arguments are almost same with ``ecell4.util.simulation.run_simulation``.

        Parameters
        ----------
        t : array or Real
            A duration or an iterable of observation times.
        solver : str or tuple, optional
            Use a name or a tuple of factory arguments because native factories
            cannot be copied or serialized with ensemble jobs.
            Solver type. Choose one from 'ode', 'gillespie', 'spatiocyte', 'meso',
            'bd', 'egfrd' and 'sgfrd'. Default is 'ode'.
            When tuple is given, the first value must be str as explained above.
            All the rest is used as arguments for the corresponding factory class.
        ndiv : int, optional
            The number of intervals, ignored for explicit observation times.
            By default the ODE solver uses 100 intervals. Other solvers log all steps.
        species_list : list of str, optional
            A list of names of Species observed. If None, log all.
            Default is None.
        observers : Observer or list, optional
            A list of extra observer references.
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
        results : ResultList
            The individual results and their aggregate statistics.

        See Also
        --------
        ecell4.extra.ensemble.run_ensemble

        """
        from ..extra.ensemble import genseeds
        # if species_list is None:
        #     species_list = list_species(model, y0.keys())

        if rndseed is None:
            rndseed = genseeds(repeat)
        elif (not isinstance(rndseed, bytes) or len(rndseed) != repeat * 4 * 2):
            raise ValueError(
                "A wrong seed for the random number generation was given. Use 'genseeds'.")

        # Jobs are copied or serialized by the selected backend. Materialize
        # one-shot inputs once so that each repeat sees the same values.
        if isinstance(t, Iterator):
            t = list(t)
        if isinstance(observers, Iterator):
            observers = tuple(observers)

        jobs: list[_Job] = [{
            'session': self, 't': t, 'solver': solver, 'myseed': rndseed, 'ndiv': ndiv,
            'species_list': species_list, 'observers': observers,
            }]

        from ..extra.ensemble import run_ensemble
        results = run_ensemble(singlerun, jobs, repeat=repeat, method=method, **kwargs)

        if results is None:
            raise RuntimeError("Session.ensemble requires a backend that waits for results.")
        assert len(results) == len(jobs) == 1
        assert len(results[0]) == repeat
        return ResultList(results[0])
