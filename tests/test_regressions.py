"""輸入、試算、匯出和啟動流程的回歸測試。"""
import csv
import io
import socket
from types import SimpleNamespace

import numpy as np
import pytest

import app
import app_views as views
import experiments
from runaway import batch, semibatch, sensitivity, t2
from runaway.demo import DEMO_REACTOR, DEMO_SEMIBATCH
from runaway.stoessel import criticality_class, mtsr, tmr_ad

FEED = (6.48, 80, 200, 1500, 3, 2000, 1, 6000, 320, 318, 298, 373.15, 400)


def test_no_backwards_or_empty_batch():
    for start, end in [(300, -1), (300, 0), (0, 1), (np.nan, 1)]:
        with pytest.raises(ValueError):
            batch.simulate(DEMO_REACTOR, start, end)
    for change in (dict(UA_V=-1), dict(C0=0), dict(rho_cp=0)):
        with pytest.raises(ValueError):
            batch.simulate(DEMO_REACTOR.with_(**change), 300, 1)


def test_feed_only_has_one_endpoint():
    r = semibatch.simulate_semibatch(DEMO_SEMIBATCH, 300, t_post=0)
    assert r.t[0] == 0 and r.t[-1] == 300 and np.all(np.diff(r.t) > 0)
    assert r.V[-1] == pytest.approx(DEMO_SEMIBATCH.V_final)
    for duration, post in [(100, -50), (np.nan, 0), (1, np.inf)]:
        with pytest.raises(ValueError):
            semibatch.simulate_semibatch(DEMO_SEMIBATCH, duration, post)


def test_invalid_feed_search_cannot_produce_a_verdict():
    for limit, end, samples in [(np.inf, 200, 2), (360, np.inf, 2), (360, 200, 2.5)]:
        with pytest.raises(ValueError):
            semibatch.max_safe_feed_rate(DEMO_SEMIBATCH, limit, t_hi=end, n_scan=samples)
    with pytest.raises(ValueError):
        semibatch.simulate_semibatch(DEMO_SEMIBATCH.with_(V0=0), 1)


def test_feed_limit_preserves_exact_search_endpoints():
    boundary = semibatch.max_safe_feed_rate(DEMO_SEMIBATCH, 900, t_lo=60, t_hi=7200, n_scan=2)
    assert boundary.t_feed_min == boundary.scan[0][0] == 60
    assert boundary.scan[-1][0] == 7200


def test_slider_decimal_ceiling_and_half_up():
    # 0.07 / 0.01 在二進位浮點數中略大於 7，仍是同一刻度。
    point = SimpleNamespace(feasible=True, t_feed_min_h=.07, T_limit=370)
    checks = semibatch.check_feed_settings(DEMO_SEMIBATCH, point, step_h=.01)
    assert [x.hours for x in checks] == [.07, .07]
    point.t_feed_min_h = 1.125
    checks = semibatch.check_feed_settings(DEMO_SEMIBATCH, point)
    assert [x.hours for x in checks] == [1.13, 1.15]


def test_t2_impossible_initial_conditions_and_switch():
    for change in (dict(UA=-1), dict(t_restore=-.1), dict(t_restore=np.nan),
                   dict(P_set=np.nan), dict(VH=0), dict(sum_NCp=0), dict(T0=0)):
        with pytest.raises(ValueError):
            t2.simulate_t2(t2.T2Params(**change), t_end=.01)
    assert t2.simulate_t2(t2.T2Params(t_restore=np.inf), t_end=.01).t[-1] == .01


def test_missing_values_cannot_be_classified():
    for bad in (np.nan, np.inf, True, None):
        with pytest.raises(ValueError):
            criticality_class(bad, 350, 380)
    with pytest.raises(ValueError):
        mtsr(300, 100, 1.01)
    with pytest.raises(ValueError):
        tmr_ad(300, 0, 100000)


def test_sensitivity_requires_matching_finite_profiles():
    for temp in ([300, 0, 330], [1, 2, np.nan], [310, 320], [[310, 320, 330]]):
        with pytest.raises(ValueError):
            sensitivity.critical_parameter([1, 2, 3], temp)
    with pytest.raises(ValueError):
        sensitivity.safety_boundary([1, 2, 3], [100, 200], [[310, 320, 330]])


def test_inverse_accepts_one_pass_trials_and_rejects_invalid_brackets():
    def estimate(trace):
        return experiments.infer_time([0, 1], [300, 310], trace, 305, 0)
    trials = [(3, False), (4, True)]
    assert estimate(iter(trials)) == estimate(trials)
    for pair in [(np.inf, True), (np.nan, True), (4, "false"), (-1, True)]:
        with pytest.raises(ValueError):
            estimate(trials + [pair])


def test_dosing_csv_records_changed_inputs_without_rounding():
    params = FEED[1:-2]
    assert views.semibatch_reactor(views.SEMIBATCH_DEFAULTS["logA"], *params).kinetics.A == 3_000_000
    assert views.semibatch_reactor(6.48, *params).kinetics.A > 3_000_000
    r = DEMO_SEMIBATCH.with_(T_feed=298.51, CA0=2001, UA_V=1234)
    result = experiments.dosing(r, 373.15123, 400)
    rows = list(csv.reader(io.StringIO(result.csv().lstrip("\ufeff"))))
    assert len(rows[0]) == 5
    for token in ("298.51", "2001", "1234", "373.15123", str(r.kinetics.A)):
        assert token in rows[1][-1] and token in rows[-1][-1]


def test_invalid_controls_remove_results():
    assert not any(app.finite_number(x) for x in (True, 10**400, np.inf, "2"))
    assert not app.valid_feed((*FEED[:3], -1, *FEED[4:]))
    for body, _ in (app.t2_view(0, None, 2, 1e6), app.t2_view(0, 400, -1, 1e6),
                    app.stoessel_view(80, 217, 2, 1.1, 180, 80, 200, .5)):
        assert body[0].className == "msg msg--alarm"
    body, _, limit = app.semibatch_view(0, *FEED)
    assert body[0].className == "msg msg--alarm" and limit == ""


def test_solver_failures_clear_charts_and_download_links(monkeypatch):
    def failed(*args):
        raise RuntimeError("integration failed")
    monkeypatch.setattr(views, "semibatch", failed)
    monkeypatch.setattr(views, "safety_map", failed)
    monkeypatch.setattr(experiments, "dosing", failed)
    monkeypatch.setattr(app, "ctx", SimpleNamespace(triggered_id="sb-compare"))
    assert app.semibatch_view(1, *FEED)[0][0].className == "msg msg--alarm"
    assert app.map_view(1, [300, 340], [1000, 2000], 11, 100, 100, 2, 2000)[0][0].className == "msg msg--alarm"
    assert app.compare_dosing(1, *FEED).className == "msg msg--alarm"


def test_busy_port_stays_with_original_listener():
    with socket.socket() as occupied:
        occupied.bind(("127.0.0.1", 0))
        occupied.listen()
        requested = occupied.getsockname()[1]
        with app.local_server(requested) as server:
            assert server.server_address[0] == "127.0.0.1"
            assert server.server_port != requested
            assert occupied.getsockname()[1] == requested
    with app.local_server(requested) as server:
        assert server.server_port == requested
