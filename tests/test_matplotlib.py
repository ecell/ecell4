"""Regression test for https://github.com/ecell/ecell4/issues/100

fig.gca(projection='3d') was removed in matplotlib 3.6+.
"""
from pathlib import Path
from typing import assert_type

import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from ecell4.plotting._core import anim_to_html, get_range_of_trajectories
from ecell4.plotting._matplotlib import __prepare_mplot3d_with_matplotlib


def test_prepare_mplot3d_returns_3d_axes() -> None:
    wrange = {'x': (0, 1), 'y': (0, 1), 'z': (0, 1)}
    fig, ax = __prepare_mplot3d_with_matplotlib(
        wrange, figsize=6, grid=True, wireframe=False, angle=None, noaxis=False)
    assert isinstance(assert_type(ax, Axes3D), Axes3D)
    plt.close(fig)


def test_trajectory_bounds_ignore_empty_tracks() -> None:
    data = [[], [(0.0, 0.0, 0.0), (2.0, 1.0, 0.5)], []]
    assert get_range_of_trajectories(data) == {
        "x": [0.0, 2.0],
        "y": [-0.5, 1.5],
        "z": [-0.75, 1.25],
    }
    assert get_range_of_trajectories([[], []]) == {axis: [0, 1] for axis in "xyz"}
    assert get_range_of_trajectories([], (1, 2, 3)) == {"x": (0, 1), "y": (0, 2), "z": (0, 3)}


def test_view_angle_and_wireframe() -> None:
    fig, ax = __prepare_mplot3d_with_matplotlib(
        {axis: (0, 1) for axis in "xyz"}, figsize=4, grid=False, wireframe=True,
        angle=(12, 34, 8.5), noaxis=True,
    )
    try:
        assert (ax.azim, ax.elev) == (12, 34)
        assert getattr(ax, "dist") == 8.5
        fig.canvas.draw()
    finally:
        plt.close(fig)


def test_video_encoding_is_text_and_cleans_up_temp_files(tmp_path: Path) -> None:
    class Video:
        def save(self, filename: str, *, fps: float, extra_args: list[str], codec: str = "libvpx") -> None:
            self.fps = fps
            self.path = Path(filename)
            self.path.write_bytes(b"video")

    video = Video()
    html = assert_type(anim_to_html(video, fps=6.25), str)
    assert video.fps == 6.25
    assert 'base64,dmlkZW8="' in html
    assert not video.path.exists()
    saved = tmp_path / "saved.webm"
    assert anim_to_html(Video(), str(saved)) == html
    assert saved.read_bytes() == b"video"
