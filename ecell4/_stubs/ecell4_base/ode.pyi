from typing import overload

from . import core as _core

class ODESolverType:
    EULER: ODESolverType
    RUNGE_KUTTA_CASH_KARP54: ODESolverType
    ROSENBROCK4_CONTROLLER: ODESolverType
    def __init__(self, value: int) -> None: ...

EULER: ODESolverType
RUNGE_KUTTA_CASH_KARP54: ODESolverType
ROSENBROCK4_CONTROLLER: ODESolverType

class ODEWorld(_core._World):
    def set_value(self, sp: _core.Species, value: float, /) -> None: ...

class ODESimulator(_core._Simulator[ODEWorld]):
    @overload
    def __init__(self, w: ODEWorld, solver_type: ODESolverType = ...) -> None: ...
    @overload
    def __init__(self, w: ODEWorld, m: _core.Model, solver_type: ODESolverType = ...) -> None: ...

class ODEFactory(_core._Factory[ODEWorld, ODESimulator]):
    def __init__(self, solver_type: ODESolverType = ..., dt: float = ...,
                 abs_tol: float = ..., rel_tol: float = ...) -> None: ...

World = ODEWorld
Simulator = ODESimulator
Factory = ODEFactory
