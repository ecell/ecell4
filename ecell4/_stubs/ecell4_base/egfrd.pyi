from typing import overload

from . import core as _core

class EGFRDWorld(_core._GridWorld):
    def set_value(self, sp: _core.Species, value: float, /) -> None: ...

class EGFRDSimulator(_core._Simulator[EGFRDWorld]):
    @overload
    def __init__(self, w: EGFRDWorld, bd_dt_factor: float = ...,
                 dissociation_retry_moves: int = ..., user_max_shell_size: float = ...) -> None: ...
    @overload
    def __init__(self, w: EGFRDWorld, m: _core.Model, bd_dt_factor: float = ...,
                 dissociation_retry_moves: int = ..., user_max_shell_size: float = ...) -> None: ...

class EGFRDFactory(_core._Factory[EGFRDWorld, EGFRDSimulator]):
    def __init__(self, matrix_sizes: _core.Integer3 = ..., bd_dt_factor: float = ...,
                 dissociation_retry_moves: int = ..., user_max_shell_size: float = ...) -> None: ...

World = EGFRDWorld
Simulator = EGFRDSimulator
Factory = EGFRDFactory

class ReactionInfo(_core._ReactionInfo[tuple[_core.ParticleID, _core.Particle]]): ...
