from __future__ import annotations

import copy
from collections.abc import Sequence
from typing import Literal, overload
import numbers
import functools

from . import parseobj
from ._typing import core
from .decorator_base import (
    Callback, DecoratorFactory, JustParseCallback as JustParseCallback, ParseDecorator,
)

from .model_parser import (
    generate_species,
    generate_list_of_species_with_coefficient,
    generate_reaction_rule_options,
    generate_reaction_rule,
    as_quantity
    )


SPECIES_ATTRIBUTES: list[tuple[core.Species, bool]] = []
REACTION_RULES: list[core.ReactionRule] = []

ENABLE_RATELAW = True
ENABLE_IMPLICIT_DECLARATION = True

class ProceedKeyword:
    __singleton = None

    def __new__(cls, *args, **kwargs):
        if cls.__singleton == None:
            cls.__singleton = super(ProceedKeyword, cls).__new__(cls)
        return cls.__singleton

    def __copy__(self):
        return self

    def __deepcopy__(self, memo):
        return self

class SpeciesAttributesCallback(Callback):

    def __init__(self):
        Callback.__init__(self)

        self.bitwise_operations: list[tuple[core.Species, bool]] = []

    def get(self):
        return copy.copy(self.bitwise_operations)

    def set(self):
        global SPECIES_ATTRIBUTES
        SPECIES_ATTRIBUTES.extend(self.bitwise_operations)

    def notify_bitwise_operations(self, obj):
        if isinstance(obj, parseobj.OrExp) and obj._elements()[-1] is ProceedKeyword():
            elems = obj._elements()[: -1]
            if len(elems) < 2 or not isinstance(elems[-1], dict):
                raise RuntimeError("A keyword 'proceed' must be placed just after a dict.")
            n = len(elems) - 1
            assert len(self.bitwise_operations) >= n
            self.bitwise_operations[-n: ] = [
                    (sp, True) for sp, _ in self.bitwise_operations[-n: ]]
        else:
            self.bitwise_operations.extend(self.generate(obj))

    @staticmethod
    def generate(obj):
        # attribute_dimensionality = {'D': '[length]**2/[time]', 'radius': '[length]'}

        if not isinstance(obj, parseobj.OrExp):
            raise TypeError('An invalid object was given [{}]'.format(repr(obj)))

        elems = obj._elements()
        rhs = elems[-1]
        if isinstance(rhs, parseobj.ExpBase):
            return ()
        elif not isinstance(rhs, dict):
            raise TypeError('parameter must be given as a dict; "{}" given'.format(type(rhs)))

        species_list = []
        for lhs in elems[: -1]:
            sp = generate_species(lhs)
            for key, value in rhs.items():
                if not isinstance(key, str):
                    raise TypeError(
                        "Attribute key must be string."
                        " '{}' was given [{}].".format(type(key).__name__, key))

                value = as_quantity(value)
                if not isinstance(value, (numbers.Real, str, bool, core.Quantity_Integer, core.Quantity_Real)):
                    raise TypeError(
                        "Attribute value must be int, float, string, boolean or Quantity."
                        " '{}' was given [{}].".format(type(value).__name__, value))
                sp.set_attribute(key, value)
            species_list.append((sp, False))
        return species_list

    def notify_comparisons(self, obj):
        raise RuntimeError(
            'ReactionRule definitions are not allowed'
            + ' in "species_attributes"')

    @staticmethod
    def reserved_keywords():
        return {'proceed': ProceedKeyword()}

class ReactionRulesCallback(Callback):

    def __init__(self):
        Callback.__init__(self)

        self.comparisons: list[core.ReactionRule] = []

    def get(self):
        return copy.copy(self.comparisons)

    def set(self):
        global REACTION_RULES
        REACTION_RULES.extend(self.comparisons)

    def notify_comparisons(self, obj):
        self.comparisons.extend(self.generate(obj))

    @staticmethod
    def generate(obj):
        if not isinstance(obj, (parseobj.EqExp, parseobj.GtExp, parseobj.LtExp)):
            raise RuntimeError('An ivalid operation was given [{!r}].'.format(obj))

        lhs, rhs = obj._lhs, obj._rhs

        if isinstance(obj._lhs, parseobj.OrExp):
            lhs = obj._lhs._elements()[0]
        else:
            lhs = obj._lhs

        if not isinstance(obj._rhs, parseobj.OrExp):
            raise RuntimeError(
                "A right-hand-side is ill-formed. OrExp must be given [{!r}].".format(obj._rhs))
        elif len(obj._rhs._elements()) == 0:
            raise RuntimeError('No product was given in the right-hand-side.')
        else:
            rhs = obj._rhs._elements()[0]
            opts = obj._rhs._elements()[1: ]

        reactants = generate_list_of_species_with_coefficient(lhs)
        products = generate_list_of_species_with_coefficient(rhs)
        reactants = tuple((sp, coef) for sp, coef in reactants if coef != 0)
        products = tuple((sp, coef) for sp, coef in products if coef != 0)

        opts = generate_reaction_rule_options(opts)
        if 'k' not in opts.keys():
            raise RuntimeError('No kinetic rate or law was given.')
        params = opts['k']

        if isinstance(obj, parseobj.EqExp):
            if not isinstance(params, (tuple, list)):
                raise RuntimeError(
                    "Parameter must be list or tuple."
                    " '{}' was given [{}].".format(type(params).__name__, params))
            elif len(params) != 2:
                raise RuntimeError(
                    "Parameter must have size, 2."
                    " '{}' was given [{}].".format(len(params), params))

            return (generate_reaction_rule(reactants, products, as_quantity(params[0]), opts.get('policy'), ENABLE_RATELAW, ENABLE_IMPLICIT_DECLARATION, opts.get('attributes')),
                    generate_reaction_rule(products, reactants, as_quantity(params[1]), opts.get('policy'), ENABLE_RATELAW, ENABLE_IMPLICIT_DECLARATION, opts.get('attributes')))
        elif isinstance(obj, parseobj.GtExp):
            return (generate_reaction_rule(reactants, products, as_quantity(params), opts.get('policy'), ENABLE_RATELAW, ENABLE_IMPLICIT_DECLARATION, opts.get('attributes')), )
        elif isinstance(obj, parseobj.LtExp):
            return (generate_reaction_rule(products, reactants, as_quantity(params), opts.get('policy'), ENABLE_RATELAW, ENABLE_IMPLICIT_DECLARATION, opts.get('attributes')), )

@overload
def get_model(
        is_netfree: Literal[False] = False, without_reset: bool = False,
        seeds: Sequence[core.Species] | None = None, effective: bool = False,
) -> core.NetworkModel: ...


@overload
def get_model(
        is_netfree: Literal[True], without_reset: bool = False,
        seeds: None = None, effective: bool = False,
) -> core.NetfreeModel: ...


@overload
def get_model(
        is_netfree: bool, without_reset: bool = False,
        seeds: Sequence[core.Species] | None = None, effective: bool = False,
) -> core.NetworkModel | core.NetfreeModel: ...


def get_model(
        is_netfree: bool = False, without_reset: bool = False,
        seeds: Sequence[core.Species] | None = None, effective: bool = False,
) -> core.NetworkModel | core.NetfreeModel:
    """
    Generate a model with parameters in the global scope, ``SPECIES_ATTRIBUTES``
    and ``REACTIONRULES``.

    Parameters
    ----------
    is_netfree : bool, optional
        Return ``NetfreeModel`` if True, and ``NetworkModel`` if else.
        Default is False.
    without_reset : bool, optional
        Do not reset the global variables after the generation if True.
        Default is False.
    seeds : list, optional
        A list of seed ``Species`` for expanding the model.
        If this is not None, generate a ``NetfreeModel`` once, and return a
        ``NetworkModel``, which is an expanded form of that with the given seeds.
        Default is None.
    effective : bool, optional
        See ``NetfreeModel.effective`` and ``Netfree.set_effective``.
        Only meaningfull with option ``is_netfree=True``.
        Default is False

    Returns
    -------
    model : NetworkModel, NetfreeModel

    """
    try:
        if seeds is not None or is_netfree:
            m = core.NetfreeModel()
        else:
            m = core.NetworkModel()

        for sp, proceed in SPECIES_ATTRIBUTES:
            m.add_species_attribute(sp, proceed)
        for rr in REACTION_RULES:
            m.add_reaction_rule(rr)

        if not without_reset:
            reset_model()

        if seeds is not None:
            return m.expand(seeds)

        if isinstance(m, core.NetfreeModel):
            m.set_effective(effective)
    except Exception as e:
        reset_model()
        raise e

    return m

def reset_model() -> None:
    """
    Reset all values, ``SPECIES_ATTRIBUTES`` and ``REACTIONRULES``,
    in the global scope.

    """
    global SPECIES_ATTRIBUTES
    global REACTION_RULES

    SPECIES_ATTRIBUTES = []
    REACTION_RULES = []

reaction_rules: DecoratorFactory[list[core.ReactionRule]] = functools.partial(
    ParseDecorator, ReactionRulesCallback
)
species_attributes: DecoratorFactory[list[tuple[core.Species, bool]]] = functools.partial(
    ParseDecorator, SpeciesAttributesCallback
)
