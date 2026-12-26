from typing import overload

from . import core as _core

class SGFRDWorld(_core._World):
    @overload
    def __init__(self, edge_lengths: _core.Real3 = ..., matrix_sizes: _core.Integer3 = ...) -> None: ...
    @overload
    def __init__(self, edge_lengths: _core.Real3, matrix_sizes: _core.Integer3,
                 rng: _core.RandomNumberGenerator) -> None: ...
    @overload
    def __init__(self, edge_lengths: _core.Real3, matrix_sizes: _core.Integer3,
                 stl_file: str, stl_format: _core.STLFormat) -> None: ...
    @overload
    def __init__(self, edge_lengths: _core.Real3, matrix_sizes: _core.Integer3,
                 rng: _core.RandomNumberGenerator, stl_file: str, stl_format: _core.STLFormat) -> None: ...
    @overload
    def __init__(self, filename: str) -> None: ...

class SGFRDSimulator(_core._Simulator[SGFRDWorld]):
    @overload
    def __init__(self, w: SGFRDWorld, bd_dt_factor: float = ...,
                 bd_reaction_length_factor: float = ...) -> None: ...
    @overload
    def __init__(self, w: SGFRDWorld, m: _core.Model, bd_dt_factor: float = ...,
                 bd_reaction_length_factor: float = ...) -> None: ...

class SGFRDFactory(_core._Factory[SGFRDWorld, SGFRDSimulator]):
    def __init__(self, matrix_sizes: _core.Integer3 = ..., bd_dt_factor: float = ...,
                 bd_reaction_length_factor: float = ...) -> None: ...

World = SGFRDWorld
Simulator = SGFRDSimulator
Factory = SGFRDFactory

class ReactionInfo(_core._ReactionInfo[tuple[_core.ParticleID, _core.Particle]]): ...
