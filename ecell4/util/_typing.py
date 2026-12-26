"""Shared types for the simulation entry points and their native backends."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import TYPE_CHECKING, Any, Literal, Protocol, Self, TypeAlias, overload

# Consumers have the binary extension but no stubs on their search path.
if TYPE_CHECKING:
    from .._stubs.ecell4_base import bd, core, egfrd, gillespie, meso, ode, sgfrd, spatiocyte
else:
    from ecell4_base import bd, core, egfrd, gillespie, meso, ode, sgfrd, spatiocyte


class Quantity(Protocol):
    """Both Pint and the native quantities provide a magnitude and units."""

    @property
    def magnitude(self) -> object: ...

    @property
    def units(self) -> object: ...


World: TypeAlias = (
    bd.BDWorld | egfrd.EGFRDWorld | gillespie.GillespieWorld | meso.MesoscopicWorld
    | ode.ODEWorld | sgfrd.SGFRDWorld | spatiocyte.SpatiocyteWorld
)


class Simulator(Protocol):
    def t(self) -> float: ...
    def run(self, duration: float, observers: Sequence[core.Observer], /) -> None: ...


class SolverFactory(Protocol):
    @overload
    def world(self, volume: float, /) -> World: ...
    @overload
    def world(self, edge_lengths: core.Real3, /) -> World: ...

    # Each concrete factory only accepts its own world. Session always passes
    # back the value returned by that same factory's world() method.
    def simulator(self, world: Any, model: core.Model, /) -> Simulator: ...
    def rng(self, rng: core.RandomNumberGenerator, /) -> Self: ...


SolverName: TypeAlias = Literal["ode", "gillespie", "spatiocyte", "meso", "bd", "egfrd", "sgfrd"]
SolverSpec: TypeAlias = SolverName | tuple[SolverName, *tuple[object, ...]]
Solver: TypeAlias = SolverSpec | SolverFactory
Time: TypeAlias = float | Iterable[float] | Quantity
Volume: TypeAlias = float | core.Real3 | Quantity
InitialValues: TypeAlias = Mapping[str, float | Quantity]
Structures: TypeAlias = Mapping[str, str | tuple[str, *tuple[object, ...]] | core.Shape]
Targets: TypeAlias = Sequence[str]
Observers: TypeAlias = core.Observer | Iterable[core.Observer]
NumberObserver: TypeAlias = (
    core.NumberObserver | core.FixedIntervalNumberObserver | core.TimingNumberObserver
)
TrajectoryObserver: TypeAlias = (
    core.FixedIntervalTrajectoryObserver | core.FixedIntervalTrackingObserver | core.TimingTrajectoryObserver
)
ObserverTuple: TypeAlias = tuple[NumberObserver, *tuple[core.Observer, ...]]
