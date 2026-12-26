from __future__ import annotations

from collections.abc import Collection, Iterable
from typing import TypeAlias

from ..util._typing import core

_Entity: TypeAlias = str | int | core.Species
_Entry: TypeAlias = tuple[str, object] | tuple[str, object, str]


def print_descriptions(desc: Iterable[Iterable[_Entry]]) -> None:
    for i, entry in enumerate(desc):
        if i > 0:
            print()
        for line in entry:
            assert len(line) == 2 or len(line) == 3
            if line[1] is None or line[1] == '':
                continue
            if len(line) == 2:
                print('{0}: {1}'.format(*line))
            else:
                print('{0}{2}{1}'.format(*line))

def __description(entity: _Entity, collections: Collection[str] | None) -> list[list[_Entry]]:
    desc = []

    if collections is None or 'uniprot' in collections:
        from . import uniprot
        desc.extend(uniprot.description(entity))

    if collections is None or 'pdb' in collections:
        from . import pdb
        desc.extend(pdb.description(entity))

    if collections is None or 'pubmed' in collections:
        from . import pubmed
        desc.extend(pubmed.description(entity))

    return desc

def description(
        entity: _Entity | Iterable[_Entity], collections: Collection[str] | None = None,
) -> None:
    if isinstance(collections, str):
        collections = [collections]

    if isinstance(entity, _Entity):
        desc = __description(entity, collections)
    else:
        desc = []
        for e in entity:
            desc.extend(__description(e, collections))

    print_descriptions(desc)

def whereis(entity: str | core.Species, collections: Collection[str] | None = None) -> None:
    if isinstance(collections, str):
        collections = [collections]

    desc = []

    if collections is None or 'uniprot' in collections:
        from . import uniprot
        desc.extend(uniprot.whereis(entity))

    print_descriptions(desc)


from .pubmed import citation

__all__ = ['description', 'whereis', 'citation']
