"""Plan steps 4.2a/4.2b: diskmint.pipeline (run_model stages, stop_after) and VHSEConvergence."""

import numpy as np
import pytest

from diskmint import pipeline
from diskmint.pipeline import VHSEConvergence


def _step(conv, i_iter, rel_change):
    """One iteration whose delta_rho/rho is the constant ``rel_change``; returns the next i_iter."""
    d = np.full((4, 3), float(rel_change))
    i_iter = conv.update(i_iter, d, np.nanmean(d), np.nanmax(d))
    conv.check_max_loops(i_iter)
    return i_iter


def test_first_two_iterations_never_count():
    conv = VHSEConvergence(10, criterion=0.05)
    for i in (0, 1):
        assert _step(conv, i, 1e-6) == i     # tiny change, but from the arbitrary Gaussian start
        assert not conv.done
    assert conv.prev_max == np.inf


def test_converged():
    conv = VHSEConvergence(10, criterion=0.05)
    for i, change in enumerate([0.9, 0.5, 0.3, 0.04]):
        _step(conv, i, change)
    assert conv.done and conv.status == 'converged' and conv.final_proceed(3)


def test_stagnated():
    conv = VHSEConvergence(10, criterion=0.05)
    for i, change in enumerate([0.9, 0.5, 0.3, 0.2, 0.25]):
        _step(conv, i, change)
    assert conv.done and conv.status == 'stagnated' and conv.proceed


def test_stagnation_tolerance_allows_a_small_rise():
    conv = VHSEConvergence(10, criterion=0.05, stagnation_tol=0.5)
    for i, change in enumerate([0.9, 0.5, 0.3, 0.2, 0.25]):
        _step(conv, i, change)
    assert not conv.done and conv.prev_max == 0.25


def test_identical_density_repeats_then_gives_up():
    conv = VHSEConvergence(2, criterion=0.05)
    i = _step(conv, 0, 0.9)
    i = _step(conv, 1, 0.5)
    i = _step(conv, 2, 0.0)            # no change: repeat iteration 2
    assert i == 1 and conv.i_redundant_iter == 1 and not conv.done
    i = _step(conv, 2, 0.0)
    assert i == 1 and conv.i_redundant_iter == 2
    _step(conv, 2, 0.0)                # nr_redundant_itr = n_loops = 2 used up
    assert conv.done and conv.status in ('gave_up', 'max_loops')


def test_max_loops():
    conv = VHSEConvergence(3, criterion=1e-9)
    for i, change in enumerate([0.9, 0.5, 0.3, 0.2]):
        _step(conv, i, change)
        if conv.done:
            break
    assert conv.done and conv.status == 'max_loops' and i == 3


def test_run_all_iterations_ignores_the_tests():
    conv = VHSEConvergence(3, criterion=0.05, run_all_iterations=True)
    for i, change in enumerate([0.9, 0.0, 0.01]):
        _step(conv, i, change)
    assert not conv.done
    _step(conv, 3, 0.01)
    assert conv.done and conv.status == 'max_loops'


def test_final_proceed_after_a_failure():
    conv = VHSEConvergence(10, proceed=False)
    assert conv.final_proceed(6) is True       # more than half of the loops ran
    conv = VHSEConvergence(10, proceed=False)
    assert conv.final_proceed(5) is False


def test_stop_after_must_be_a_stage():
    with pytest.raises(ValueError, match='stop_after'):
        pipeline.run_model(object(), stop_after='nope')


def test_stop_after_ends_the_run(tmp_path, monkeypatch):
    """stop_after='vhse' runs the stages up to vhse and none after it."""
    ran = []
    for name in pipeline.STAGES:
        monkeypatch.setattr(pipeline, 'stage_' + name, lambda mint, run, _n=name: ran.append(_n))

    class FakePara:
        incl, phi = 0.0, 0.0

    class FakeMint:
        parameters = FakePara()
        file_dir = str(tmp_path)

    import os
    cwd = os.getcwd()
    pipeline.run_model(FakeMint(), stop_after='vhse')
    assert ran == list(pipeline.STAGES[:pipeline.STAGES.index('vhse') + 1])
    assert os.getcwd() == cwd
