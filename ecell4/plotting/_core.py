from __future__ import annotations

import base64
import os.path
from collections.abc import Iterable, Sequence
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Protocol

from ..util._typing import core


class _Animation(Protocol):
    # Matplotlib annotates fps as int, but its ffmpeg writer also passes through
    # fractional rates. Keep the requested frame interval intact.
    def save(self, filename: str, /, *, fps: Any, extra_args: list[str], codec: str = ...) -> None: ...


class _Position(Protocol):
    def __getitem__(self, index: int, /) -> float: ...


def get_range_of_world(world: core.WorldInterface, scale: float = 1.0) -> dict[str, list[float]]:
    edge_lengths = world.edge_lengths() * scale
    max_length = max(edge_lengths[i] for i in range(3))

    rangex = [(edge_lengths[0] - max_length) * 0.5,
              (edge_lengths[0] + max_length) * 0.5]
    rangey = [(edge_lengths[1] - max_length) * 0.5,
              (edge_lengths[1] + max_length) * 0.5]
    rangez = [(edge_lengths[2] - max_length) * 0.5,
              (edge_lengths[2] + max_length) * 0.5]

    return {'x': rangex, 'y': rangey, 'z': rangez}

def get_range_of_trajectories(
        data: Iterable[Iterable[_Position]], plot_range=None,
) -> dict[str, Sequence[float]]:
    from ecell4_base.core import Real3

    if plot_range is None:
        points = chain.from_iterable(data)
        first = next(points, None)
        if first is None:
            return {axis: [0.0, 1.0] for axis in 'xyz'}

        lower = [first[i] for i in range(3)]
        upper = lower.copy()
        for point in points:
            for i in range(3):
                value = point[i]
                lower[i] = min(lower[i], value)
                upper[i] = max(upper[i], value)

        # Use the longest axis for all three ranges so distances are to scale.
        length = max(hi - lo for lo, hi in zip(lower, upper))
        return {
            axis: [(lo + hi - length) * 0.5, (lo + hi + length) * 0.5]
            for axis, lo, hi in zip('xyz', lower, upper)
        }
    elif isinstance(plot_range, dict):
        return plot_range
    elif isinstance(plot_range, (list, tuple)):
        if len(plot_range) != 3:
            raise ValueError(
                'The size of plot_range [{}] must be 3.'.format(len(plot_range)))
        elif (isinstance(plot_range[0], (list, tuple)) and
                isinstance(plot_range[1], (list, tuple)) and
                isinstance(plot_range[2], (list, tuple))):
            return {'x': plot_range[0], 'y': plot_range[1], 'z': plot_range[2]}
        else:
            return {'x': (0, plot_range[0]),
                    'y': (0, plot_range[1]),
                    'z': (0, plot_range[2])}
    elif isinstance(plot_range, Real3):
        return {'x': (0, plot_range[0]),
                'y': (0, plot_range[1]),
                'z': (0, plot_range[2])}
    else:
        raise ValueError(
            'plot_range must be list, tuple or dict. [{}] was given.'.format(
                repr(plot_range)))

def anim_to_html(anim: _Animation, filename: str | None = None, fps: float = 6,
                 crf: int = 10, bitrate: str = '1M') -> str:
    VIDEO_TAG = """<video controls>
     <source src="data:video/x-webm;base64,{0}" type="video/webm">
     Your browser does not support the video tag.
    </video>"""
    encoded = getattr(anim, "_encoded_video", None)
    if encoded is None:
        if filename is None:
            with TemporaryDirectory() as directory:
                path = Path(directory) / "animation.webm"
                anim.save(str(path), fps=fps, codec="libvpx",
                          extra_args=["-auto-alt-ref", "0", "-crf", str(crf), "-b:v", bitrate])
                video = path.read_bytes()
        else:
            anim.save(filename, fps=fps, extra_args=["-vcodec", "libvpx"])
            video = Path(filename).read_bytes()
        encoded = base64.b64encode(video).decode("ascii")
        setattr(anim, "_encoded_video", encoded)
    return VIDEO_TAG.format(encoded)


def display_anim(ani: _Animation, output: str | None = None, fps: float = 6,
                 crf: int = 10, bitrate: str = '1M') -> None:
    if output is None:
        from IPython.display import display, HTML
        display(HTML(anim_to_html(ani, output, fps=fps, crf=crf, bitrate=bitrate)))
    elif os.path.splitext(output.lower())[1] == '.webm':
        ani.save(output, fps=fps, codec='libvpx', extra_args=['-auto-alt-ref', '0', '-crf', str(crf), '-b:v', bitrate])
    elif os.path.splitext(output.lower())[1] == '.mp4':
        ani.save(output, fps=fps, codec='mpeg4', extra_args=['-crf', str(crf), '-b:v', bitrate])
    else:
        raise ValueError(
            "An output filename is only accepted with extension '.webm' or 'mp4'.")

from ..util.model_parser import Visitor, dispatch, RATELAW_RESERVED_FUNCTIONS, RATELAW_RESERVED_CONSTANTS
import ecell4_base

class EvalVisitor(Visitor):

    def __init__(self, variables):
        self.variables = variables

    def visit_const(self, obj):
        if str(obj) not in RATELAW_RESERVED_CONSTANTS:
            raise ValueError()
        return RATELAW_RESERVED_CONSTANTS[str(obj)]

    def visit_species(self, obj):
        pttrn = ecell4_base.core.Species(str(obj))
        return sum(ecell4_base.core.count_species_matches(pttrn, key) * value for key, value in self.variables.items())

    def visit_func(self, obj, *args):
        print(obj)
        assert obj._elems[0].name in RATELAW_RESERVED_FUNCTIONS
        return RATELAW_RESERVED_FUNCTIONS[obj._elems[0].name](*args)

    def visit_expression(self, obj, *args):
        return obj._execute(*args)

def eval_key(observable, targets, data, err=None):
    assert len(data) == len(targets) + 1
    assert err is None or len(err) == len(data)

    from ecell4.util.decorator_base import just_parse
    parsed = just_parse().eval(observable)

    import numpy
    variables = dict(zip(targets, data[1: ]))

    #XXX: The second return value is for standard deviations (err)
    return (dispatch(parsed, EvalVisitor(variables)), None)
