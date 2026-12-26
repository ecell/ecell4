from __future__ import annotations

import pathlib
from collections.abc import Sequence, Set
from typing import Protocol, TypeAlias

from ..util._typing import core
from ..util.session import load_world


class _Space(Protocol):
    def as_base(self) -> core.WorldInterface: ...


_Source: TypeAlias = core.WorldInterface | _Space | str | pathlib.PurePath


def save_bd5(
        space: _Source | Sequence[_Source] | Set[_Source], filename: str,
        group_index: int = 0, object_name: str = "molecule", spatial_unit: str = "meter",
        time_unit: str = "second", trunc: bool = False, with_radius: bool = False,
) -> None:
    """Save a space in the BDML-BD5 format (https://github.com/openssbd/BDML-BD5).

    Open file for read/write, if it already exists, and create a new file, otherwise.
    If trunc is True, always create a new file.
    A new group named `group_name` is created. If the group already exists, returns
    an exception.

    Parameters
    ----------
    space : Space, str, pathlib.PurePath, list, tuple or set
        A space or world that supports list_particles(). If a path is given, the space is
        loaded from the given path. If this is an iterable (list, tuple, set), apply
        this function to each element of the given.
    filename : str
        A HDF5 filename.
    group_index : int, optional
        An index of the group written (0, 1, ..., n). Defaults to 0.
    object_name : str, optional
        A name of the object. Its length must be less than 128. Defaults to "molecule".
    spatial_unit : str, optional
        An unit of the length scale. Its length must be less than 16. Defaults to "meter".
    time_unit : str, optional
        An unit of the time scale. Its length must be less than 16. Defaults to "second".
    trunc : bool, optional
        Whether truncate file or not. If True, always overwrite the file when open it.
        Defaults to False.
    with_radius : bool, optional
        Whether save the radius of particles. If True, particles are saved as 'sphere',
        otherwise, as 'point'. Defaults to False.

    """
    if isinstance(space, (str, pathlib.PurePath)):
        space = load_world(str(space))
    elif isinstance(space, (Sequence, Set)):
        for i, item in enumerate(space):
            save_bd5(
                item, filename, group_index + i, object_name, spatial_unit, time_unit,
                trunc if i == 0 else False, with_radius)
        return
    if not isinstance(space, core.WorldInterface):
        space = space.as_base()
    core._save_bd5(space, filename, group_index, object_name, spatial_unit, time_unit, trunc, with_radius)
