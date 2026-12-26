from typing import TYPE_CHECKING, assert_type

import numpy as np

from ecell4 import get_model, reaction_rules, species_attributes
from ecell4.meta.implementations import _Voxel, _VoxelReaction
from ecell4.prelude import ParticleID, ReactionRule, Species
from ecell4.mca import generate_full_rank_matrix, invdiag
from ecell4.util.decorator_base import just_parse

if TYPE_CHECKING:
    from ecell4.util.parseobj import AnyCallable

    X: AnyCallable
    Y: AnyCallable


def test_context_manager_restores_dynamic_symbols() -> None:
    with reaction_rules():
        X > Y | 1.0
    assert "X" not in globals()
    assert "Y" not in globals()
    assert get_model().num_reaction_rules() == 1


def test_parser_supports_decorators_and_expression_parameters() -> None:
    @just_parse
    def parse():
        X > Y | 1.0

    assert len(parse()) == 1
    parser = just_parse()
    assert str(parser.eval("-X")._elements()[0]) == "X"
    assert parser.eval("a + 2", {"a": 3}) == 5


def test_decorators_preserve_parameters_and_type_the_result() -> None:
    rate = 1.0

    @reaction_rules
    def rules(scale: float, *, factor: float = 1.0) -> None:
        X > Y | (rate * scale * factor)

    @species_attributes
    def attributes() -> None:
        X | {"radius": 1.0}

    assert assert_type(rules(2.0), list[ReactionRule])[0].k() == 2.0
    assert rules(2.0, factor=3.0)[0].k() == 6.0
    pairs = assert_type(attributes(), list[tuple[Species, bool]])
    assert pairs[0][0].serial() == "X"
    assert pairs[0][1] is False


def test_matrix_helpers_use_supported_numpy_types() -> None:
    np.testing.assert_array_equal(invdiag([2.0, 0, -4.0]), np.diag([0.5, 0, -0.25]))
    matrix = np.array([[1.0, 2.0], [2.0, 4.0]])
    link, kernel, independent = generate_full_rank_matrix(matrix)
    np.testing.assert_allclose(link @ matrix[independent], matrix)
    np.testing.assert_allclose(matrix @ kernel, 0)


def test_adapter_records_do_not_require_native_voxel_constructors() -> None:
    voxel = _Voxel(Species("X"), 42, 0.5, 0.25)
    record = _VoxelReaction(1.0, [], [(ParticleID(), voxel)])
    assert record.t() == 1.0
    assert record.reactants() == []
    (_, item), = record.products()
    assert assert_type(item.species(), Species).serial() == "X"
    assert (item.coordinate(), item.radius(), item.D()) == (42, 0.5, 0.25)
