import pickle
import runpy
from collections.abc import Sequence
from pathlib import Path
from typing import assert_type

import numpy as np
from numpy.typing import NDArray
import pytest
from ecell4_base import bd, core, ode

from ecell4 import Session, ensemble_simulations, get_model, number_observer, run_simulation
from ecell4.extra import ensemble
from ecell4.extra.bdml import save_bd5
from ecell4.extra.ensemble import genseeds, getseed, run_serial
from ecell4.util.session import Result, ResultList


def test_observer_overloads() -> None:
    default = assert_type(number_observer(), core.NumberObserver)
    interval = assert_type(number_observer(0.25), core.FixedIntervalNumberObserver)
    timed = assert_type(number_observer([0.0, 1.0]), core.TimingNumberObserver)
    assert isinstance(default, core.NumberObserver)
    assert isinstance(interval, core.FixedIntervalNumberObserver)
    assert interval.dt() == 0.25
    assert isinstance(timed, core.TimingNumberObserver)
    assert isinstance(number_observer(targets=["X"]), core.NumberObserver)
    assert isinstance(number_observer(1, ("X",)), core.FixedIntervalNumberObserver)
    assert isinstance(number_observer(iter([0, 1]), ["X"]), core.TimingNumberObserver)


def test_session_and_shortcut_agree() -> None:
    model = assert_type(get_model(), core.NetworkModel)
    assert isinstance(model, core.NetworkModel)
    assert isinstance(assert_type(get_model(is_netfree=True), core.NetfreeModel), core.NetfreeModel)
    session = Session(model, y0={"X": 5})
    result = assert_type(session.run(1.0, ndiv=2, solver=ode.Factory()), Result)
    assert isinstance(result.world, ode.ODEWorld)
    assert assert_type(result.species_list(), list[str]) == ["X"]
    assert assert_type(result.data(), list[list[float]]) == [[0, 5], [0.5, 5], [1, 5]]
    other = assert_type(run_simulation([0, 0.5, 1], {"X": 5}, model=model, solver=("ode",)), Result)
    values = assert_type(result.as_array(), NDArray[np.float64])
    np.testing.assert_array_equal(other.as_array(), values)
    assert assert_type(result.as_array(np.float32), NDArray[np.float32]).dtype == np.float32
    with pytest.raises(ValueError, match="time point"):
        session.run([])
    assert session.run(iter([0, 1]), species_list=["X"]).data() == [[0, 5], [1, 5]]


def test_native_factory_preserves_world_and_simulator_types() -> None:
    factory = ode.Factory(dt=0.1)
    world = assert_type(factory.world(volume=1.0), ode.ODEWorld)
    simulator = assert_type(factory.simulator(world, get_model()), ode.ODESimulator)
    assert isinstance(simulator, ode.ODESimulator)
    assert assert_type(simulator.world(), ode.ODEWorld) is world
    assert assert_type(world.t(), float) == 0.0


def test_single_result_ensemble() -> None:
    with pytest.warns(UserWarning, match="Only one item"):
        results = assert_type(
            ensemble_simulations(1, {"X": 3}, ndiv=1, repeat=1, rndseed=genseeds(1)),
            ResultList,
        )
    assert len(results) == 1
    first = assert_type(results[0], Result)
    assert assert_type(results[:1], Sequence[Result]) == [first]
    assert results.data() == first.data()
    assert results.species_list() == ["X"]
    assert results.error() == []


def test_ensemble_seed_and_round_trip() -> None:
    seeds = assert_type(genseeds(2), bytes)
    assert len(seeds) == 16
    results = Session(y0={"X": 2}).ensemble(1, ndiv=2, repeat=2, rndseed=seeds)
    assert len(results) == 2
    np.testing.assert_array_equal(results.data(), [[0, 2], [0.5, 2], [1, 2]])
    np.testing.assert_array_equal(results.error(), [[0, 0], [0.5, 0], [1, 0]])
    restored = pickle.loads(pickle.dumps(results))
    np.testing.assert_array_equal(restored.data(), results.data())
    assert restored.species_list() == results.species_list()
    with pytest.raises(ValueError, match="wrong seed"):
        Session().ensemble(1, repeat=2, rndseed=genseeds(1))


def test_each_repeat_receives_all_observation_times() -> None:
    times = (step / 2 for step in range(3))
    results = Session(y0={"X": 2}).ensemble(times, solver=("ode",), repeat=2)
    assert results[0].data() == results[1].data() == [[0, 2], [0.5, 2], [1, 2]]


def test_serial_results_follow_the_callback_type() -> None:
    def worker(seed: bytes, job_id: int, task_id: int) -> int:
        return getseed(seed, task_id) + job_id

    results = run_serial(worker, [b"00000001ffffffff"], n=2)
    assert assert_type(results, list[list[int]]) == [[2, 2**31]]


@pytest.mark.parametrize("backend", ["sge", "slurm"])
def test_cluster_scripts_preserve_typed_functions(
    backend: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    def worker(items: Sequence[str], job_id: int, task_id: int) -> str:
        return ", ".join(items)

    scheduler = ensemble.sge if backend == "sge" else ensemble.slurm
    monkeypatch.setattr(scheduler, "run", lambda *args, **kwargs: [])
    run = ensemble.run_sge if backend == "sge" else ensemble.run_slurm
    assert run(worker, [["a", "b"]], path=str(tmp_path), wait=False) is None
    script, = tmp_path.glob("*.py")
    variable = "SGE_TASK_ID" if backend == "sge" else "SLURM_ARRAY_TASK_ID"
    monkeypatch.setenv(variable, "1")
    namespace = runpy.run_path(str(script))
    result_file = Path(namespace["filenames"][0])
    assert pickle.loads(result_file.read_bytes()) == "a, b"
    with pytest.raises(RuntimeError, match="lambda"):
        run(lambda x, i, j: x, [1], path=str(tmp_path))


def test_bd5_accepts_a_native_particle_world(tmp_path: Path) -> None:
    output = tmp_path / "world.bd5"
    save_bd5(bd.Factory().world(1.0), str(output), trunc=True)
    assert output.read_bytes().startswith(b"\x89HDF\r\n\x1a\n")


def _worker(value: int, job_id: int, task_id: int) -> int:
    if value < 0:
        raise ValueError("negative value")
    return value + job_id + task_id


def test_multiprocessing_preserves_result_order_and_errors() -> None:
    results = ensemble.run_multiprocessing(_worker, [1, 2], n=2, nproc=2)
    assert assert_type(results, list[list[int]]) == [[3, 4], [5, 6]]
    with pytest.raises(ValueError, match="negative value"):
        ensemble.run_multiprocessing(_worker, [-1], nproc=1)
