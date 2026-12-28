"""Regression checks for decisions shown in the project report."""
import json
from pathlib import Path

import numpy as np
import pytest

import app_views as views
import experiments
from runaway import t2
from runaway.demo import DEMO_REACTOR
from runaway.stoessel import assess


@pytest.mark.parametrize("initial", [{"P0": 45.}, {"P0": 46.}, {"T0": 600.}])
def test_already_at_stop(initial):
    result = t2.simulate_t2(t2.T2Params(**initial))
    assert result.exploded and result.t_rupture == 0 and result.steps == result.nfev == 0
    assert result.t.tolist() == [0.]


def test_incomplete_integration_is_not_an_event(monkeypatch):
    from types import SimpleNamespace

    def incomplete(rhs, span, y, **kwargs):
        last = y.copy()
        last[4] = 575.
        return SimpleNamespace(t=np.array([0., .1]), y=np.column_stack([y, last]),
                               t_events=[np.array([])]*3, nfev=120, status=-1)

    monkeypatch.setattr(t2, "solve_ivp", incomplete)
    res = t2.simulate_t2()
    assert res.diverged and not res.exploded and not np.isfinite(res.t_rupture)
    with pytest.raises(RuntimeError, match="未收斂"):
        t2.critical_UA()
    with pytest.raises(RuntimeError, match="未收斂"):
        t2.restore_window(1e6)
    assert views.t2(0, 400, 4, 1e6).error


def test_no_cooling_needed_for_short_horizon():
    assert t2.critical_UA(t_end=.1) == 0
    with pytest.raises(ValueError):
        t2.critical_UA(UA_hi=np.nan)


@pytest.mark.parametrize("method", ["RK45", "Radau", "BDF"])
def test_solver_comparison_includes_disk(method):
    r = t2.simulate_t2(method=method, rtol=1e-6, atol=1e-8, max_step=np.inf, disk_first_step=1e-8)
    assert not r.diverged and r.exploded and r.steps == r.t.size-1 < r.nfev
    assert r.t_disk_burst in r.t and 0 < r.t_rupture - r.t_disk_burst < 2e-6
    assert r.t_rupture == pytest.approx(3.63365, abs=.001)
    assert r.P[-1] == pytest.approx(45, abs=1e-5)


def test_tangent_and_equality_are_not_strictly_below_limit():
    tc, _ = views.semenov_critical(DEMO_REACTOR)
    assert views.semenov(DEMO_REACTOR, tc).status.tone == "caution"
    assert assess(300, 350, 350, 360).criticality == 3
    assert assess(300, 360, 350, 360).criticality == 4
    assert assess(300, 350, 350, 350).criticality == 5


def test_inverse_encloses_samples_and_never_extrapolates():
    time, temp = [0, 1, 2, 3], [420, 460, 490, 500]
    trace = [(0, False), (2.1, True), (1.9, False)]
    estimate = experiments.infer_time(time, temp, trace, 490, .01)
    assert (estimate.earliest_h, estimate.latest_h) == (1, 3)
    assert estimate.margin_low_min == pytest.approx(-66)
    assert estimate.margin_high_min == pytest.approx(66)
    assert estimate.position == "與界線重疊"
    assert experiments.infer_time(time, temp, trace, 420, 0).position == "界線之前"
    assert experiments.infer_time(time, temp, trace, 500, 0).position == "界線之後"
    for reading, err in [(420, .01), (500, .01), (460, -1), (np.nan, 0)]:
        with pytest.raises(ValueError):
            experiments.infer_time(time, temp, trace, reading, err)
    with pytest.raises(ValueError, match="嚴格遞增"):
        experiments.infer_time(time, [420, 460, 460, 480], trace, 460, 0)
    with pytest.raises(ValueError, match="未夾住"):
        experiments.infer_time(time, temp, trace[:1], 460, 0)


def test_archived_reports_are_strict_json():
    def invalid(token):
        raise ValueError(token)

    docs = Path(__file__).resolve().parents[1] / "docs"
    for name in ("results", "verification"):
        data = json.loads((docs / f"{name}.json").read_text(encoding="utf8"), parse_constant=invalid)
        if name == "results":
            half = data["t2"]["half_batch"]
            assert half["diverged"] and half["t_rupture_h"] is None
            assert all(row["t_disk_h"] < row["t_stop_h"] for row in data["solver_comparison_t2"])
        else:
            assert len(data["cooling"]["readings"]) == 3 and len(data["dosing"]["profiles"]) == 4
