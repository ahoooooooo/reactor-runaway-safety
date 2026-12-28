"""構想書指定對照、搜尋與容易誤判的邊界條件。"""
import csv
import io
import numpy as np
import pytest

import app_views as views
import experiments
from runaway import t2, semibatch
from runaway.sensitivity import critical_parameter


def test_recovery_outcomes_and_bracket():
    result = experiments.recovery(1e6, 400)
    base, early, late = result.curves
    assert base[1][-1] == pytest.approx(3.63365, abs=1e-4)
    assert early[1][-1] == 24 and early[3].max() < 45
    assert late[1][-1] == pytest.approx(3.68454, abs=1e-4)
    assert late[3][-1] == pytest.approx(45)
    lo = max(t for t, failed in result.trace if not failed)
    hi = min(t for t, failed in result.trace if failed)
    assert 3.36 < lo < hi < 3.362 and hi-lo <= .001
    # 以更小的最大步長重做界線的兩端。
    for hour, failure in [(lo, False), (hi, True)]:
        r = t2.simulate_t2(t2.T2Params(UA_restore=1e6, t_restore=hour), t_end=24, max_step=.02)
        assert r.exploded == failure and not r.diverged


def test_no_feasible_recovery():
    assert t2.restore_window(0).last_clear is None


def test_right_censored_recovery():
    assert t2.restore_window(1e6, t_hi=1).first_failure is None


def test_observation_horizon():
    p = t2.T2Params(UA=94000)
    assert not t2.simulate_t2(p).exploded
    assert t2.simulate_t2(p, t_end=24).exploded


def test_initial_disk_open_and_low_flow():
    p = t2.T2Params(P_set=t2.psig_to_atm_abs(25))
    result = t2.simulate_t2(p, t_end=.1)
    assert result.t_disk_burst == 0
    assert result.P[-1] < p.P0


def test_dosing_same_volume_and_export():
    exp = experiments.dosing(views.SB, 373.15, 400)
    assert [row[-1] for row in exp.rows] == ["Class 4", "Class 1"]
    assert [row[3] for row in exp.rows] == ["407.7", "365.4"]
    for _, hours, _, _ in exp.curves:
        assert np.all(np.diff(hours) > 0) and hours[-1] == 4
    rows = list(csv.reader(io.StringIO(exp.csv().lstrip("\ufeff"))))
    assert len(rows) == 1 + sum(len(c[1]) for c in exp.curves)
    assert all(len(row) == 5 for row in rows)


def test_non_monotone_feed_search(monkeypatch):
    # 中間有可行區間，但 48 h 不可行，不能只檢查最慢一點。
    from types import SimpleNamespace
    def fake(r, seconds, rtol):
        return SimpleNamespace(MTSR_max=350 + (np.log(seconds/600))**2, T_max=340, X_ac_max=.2)
    monkeypatch.setattr(semibatch, "simulate_semibatch", fake)
    answer = semibatch.max_safe_feed_rate(views.SB, 351)
    assert answer.feasible and answer.t_feed_min == pytest.approx(600/np.e)
    assert answer.MTSR_max <= 351


def test_endpoint_does_not_define_peak():
    assert np.isnan(critical_parameter(np.arange(1., 5.), np.array([1., 1., 1., 2.]))[0])
    with pytest.raises(ValueError):
        critical_parameter(np.ones(4), np.ones(4))


def test_exact_tangent_and_no_cooling():
    r = views.batch_reactor(11.3, 100, 100, 2000, 2, 2000)
    sys = views.semenov_system(r)
    tc, t = sys.critical_point()
    assert sys.steady_states(tc) == pytest.approx([t])
    assert len(sys.steady_states(tc-1e-7)) == 2
    assert not len(sys.steady_states(tc+1e-7))
    assert views.semenov(r.with_(UA_V=0), tc).error



def test_t2_probe_event_alignment():
    data = views.t2(0, 400, 4, 1e6).cursor
    i = data["time"].index(data["events"]["破裂片開啟"])
    assert data["channels"]["壓力 (atm)"][i] == pytest.approx(t2.psig_to_atm_abs(400))
    assert data["time"][-1] > data["time"][i]


def test_feed_probe_peak():
    data = views.semibatch(views.SB, 373.15, 400, 2).cursor
    i = data["time"].index(data["events"]["最高 MTSR"])
    assert data["channels"]["MTSR (K)"][i] == pytest.approx(365.38, abs=.02)


def test_input_errors_clear_results():
    import app
    for body, status in (app.t2_view("", 400, 2, 1e6),
                         app.stoessel_view(80, 217, 0, 1, 180, 80, 200, .5)):
        assert body[0].className == "msg msg--alarm"
    assert not app.valid_feed([6.48, 80, 200, 1500, 3, 2000, 1, 6000, 0, 318, 298, 373, 400])


def test_feed_search_limits():
    with pytest.raises(ValueError):
        semibatch.max_safe_feed_rate(views.SB, 373, t_lo=100, t_hi=50)
    r = semibatch.max_safe_feed_rate(views.SB, 300, n_scan=3)
    assert not r.feasible and len(r.scan) == 3
    assert r.MTSR_max == min(row[1] for row in r.scan)
