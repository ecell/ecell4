from __future__ import annotations

import sys
from typing import TextIO

from ._typing import NumberObserver, TrajectoryObserver, World, core

from .viz import plot_number_observer, plot_trajectory, plot_world
from .session import load_world


def _as_string(val: object) -> str:
    if isinstance(val, core.Quantity_Integer):
        if val.units == '':
            return str(val.magnitude)
        return "Quantity_Integer({:d}, '{:s}')".format(val.magnitude, val.units)
    elif isinstance(val, core.Quantity_Real):
        if val.units == '':
            return str(val.magnitude)
        return "Quantity_Real({:g}, '{:s}')".format(val.magnitude, val.units)
    elif isinstance(val, str):
        return repr(val)
    return str(val)

def _show_species(sp: core.Species, proceed: bool = False, f: TextIO = sys.stdout) -> None:
    attributes = ', '.join("'{:s}': {:s}".format(key, _as_string(val)) for key, val in sp.list_attributes())
    if proceed:
        f.write("{:s} | {{{:s}}} | proceed\n".format(sp.serial(), attributes))
    else:
        f.write("{:s} | {{{:s}}}\n".format(sp.serial(), attributes))

def _show_reaction_rule(rr: core.ReactionRule, f: TextIO = sys.stdout) -> None:
    desc = rr.get_descriptor()
    if desc is None:
        lhs = ' + '.join(sp.serial() for sp in rr.reactants())
        rhs = ' + '.join(sp.serial() for sp in rr.products())
        k = _as_string(rr.get_k())
    else:
        lhs = ' + '.join('{:g} * {:s}'.format(coef, sp.serial()) if coef != 1 else sp.serial() for sp, coef in zip(rr.reactants(), desc.reactant_coefficients()))
        rhs = ' + '.join('{:g} * {:s}'.format(coef, sp.serial()) if coef != 1 else sp.serial() for sp, coef in zip(rr.products(), desc.product_coefficients()))
        if isinstance(desc, core.ReactionRuleDescriptorPyfunc):
            k = desc.as_string()
        elif isinstance(desc, core.ReactionRuleDescriptorMassAction):
            k = _as_string(desc.get_k())
        else:
            k = _as_string(rr.get_k())

    attributes = rr.list_attributes()
    if len(attributes) == 0:
        attributes = ""
    else:
        attributes = ', '.join("'{:s}': {:s}".format(key, _as_string(val)) for key, val in attributes)
        attributes = " | {{{:s}}}".format(attributes)

    f.write("{:s} > {:s} | {:s}{:s}\n".format(lhs, rhs, k, attributes))

def _show_model(m: core.Model, f: TextIO = sys.stdout) -> None:
    for sp, proceed in zip(m.species_attributes(), m.species_attributes_proceed()):
        _show_species(sp, proceed, f)
    f.write('\n')
    for rr in m.reaction_rules():
        _show_reaction_rule(rr, f)

def show(
        target: core.Model | core.Species | core.ReactionRule | NumberObserver | World
        | TrajectoryObserver | str,
        *args, **kwargs,
) -> None:
    """
    An utility function to display the given target object in the proper way.

    Parameters
    ----------
    target : Model, Species, ReactionRule, NumberObserver, TrajectoryObserver, World, str
        Models, species and reaction rules are printed as model declarations.
        When a NumberObserver object is given, show it with viz.plot_number_observer.
        When a TrajectoryObserver object is given, show it with viz.plot_trajectory_observer.
        When a World or a filename suggesting HDF5 is given, show it with viz.plot_world.

    """
    if isinstance(target, NumberObserver):
        plot_number_observer(target, *args, **kwargs)
    elif isinstance(target, TrajectoryObserver):
        plot_trajectory(target, *args, **kwargs)
    elif isinstance(target, World):
        plot_world(target, *args, **kwargs)
    elif isinstance(target, core.Model):
        _show_model(target)
    elif isinstance(target, core.Species):
        _show_species(target, False)
    elif isinstance(target, core.ReactionRule):
        _show_reaction_rule(target)
    elif isinstance(target, str):
        try:
            w = load_world(target)
        except RuntimeError:
            raise ValueError("The given target [{}] is not supported.".format(repr(target)))
        else:
            show(w, *args, **kwargs)
    else:
        raise ValueError("The given target [{}] is not supported.".format(repr(target)))
