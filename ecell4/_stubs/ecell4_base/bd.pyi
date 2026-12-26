from typing import overload

from . import core as _core

class BDWorld(_core._GridWorld): ...

class BDSimulator(_core._Simulator[BDWorld]):
    @overload
    def __init__(self, w: BDWorld, bd_dt_factor: float = ...) -> None: ...
    @overload
    def __init__(self, w: BDWorld, m: _core.Model, bd_dt_factor: float = ...) -> None: ...

class BDFactory(_core._Factory[BDWorld, BDSimulator]):
    def __init__(self, matrix_sizes: _core.Integer3 = ..., bd_dt_factor: float = ...) -> None: ...

World = BDWorld
Simulator = BDSimulator
Factory = BDFactory

class ReactionInfo(_core._ReactionInfo[tuple[_core.ParticleID, _core.Particle]]): ...
