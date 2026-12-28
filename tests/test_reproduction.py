"""圖表、搜尋與匯出的數字必須能由同一組輸入重現。"""
import csv
import io
from types import SimpleNamespace

import numpy as np
import pytest

import app
import app_views as views
import experiments
from runaway import semibatch, t2
from runaway.demo import DEMO_SEMIBATCH
from runaway.kinetics import R


def rows(data):
    return list(csv.reader(io.StringIO(data.removeprefix("\ufeff"))))


def test_tangent_below_former_lower_limit():
    r = views.batch_reactor(14, 60, 100, 2000, 2, 2000)
    system = views.semenov_system(r)
    tc, reaction = system.critical_point()
    assert tc == pytest.approx(166.355632, abs=1e-6)
    assert system.q_gen(reaction) == pytest.approx(system.q_rem(reaction, tc))
    assert system.q_gen(reaction) * r.kinetics.E / (R * reaction**2) == pytest.approx(system.UA)
    assert system.steady_states(tc) == pytest.approx([reaction])
    with pytest.raises(ValueError):
        system.critical_point(T_lo=200)


def test_high_temperature_root_is_plotted():
    r = views.batch_reactor(8, 160, 20, 200, 1, 10000)
    tc, _ = views.semenov_critical(r)
    view = views.semenov(r, tc - 40)
    fig = view.figures[0]
    dots, = [trace for trace in fig.data if trace.name == "穩態點"]
    assert dots.x == pytest.approx([855.815705, 988.080841], abs=1e-5)
    assert fig.layout.xaxis.range[1] > max(dots.x)
    assert fig.layout.yaxis.range[1] > max(dots.y)
    assert f"{dots.x[-1]:.2f}" in view.status.detail


def test_manual_and_exact_tangent_modes():
    params = (11.3, 100, 100, 2000, 2, 2000)
    for exact, tone in ((False, "normal"), (True, "caution")):
        body, alert, hidden = app.semenov_action(325.5, exact, *params)
        assert hidden == exact and tone in alert.className
        assert body
    with pytest.raises(ValueError):
        views.semenov_system(views.batch_reactor(*params[:-1], 0)).critical_point()


def test_batch_critical_count_is_not_zero_for_an_undefined_comparison():
    r = views.batch_reactor(11.3, 100, 100, 2000, 2, 2000)
    tc, _ = views.semenov_critical(r)
    assert views.batch(r, [tc], .5).status.tone == "caution"
    assert views.batch(r.with_(UA_V=0), [325], .5).value("高於臨界的曲線") == "—"


def test_stoessel_equality_matches_readout_and_table():
    v = views.stoessel(30, 100, 2, 1, 80, 80, 200, .5)
    assert v.status.title == "Stoessel Class 3"
    assert v.table[0][2:] == ("+0.00 K", "已達或超過")
    assert v.readouts[1].tone == "alarm"


def test_recovery_export_distinguishes_stop_and_requested_time():
    exp = experiments.recovery(1e6, 400)
    exported = rows(exp.trials_csv())[1:]
    assert len(exported) == len(exp.trace) == 14
    assert [(float(row[1]), row[3] != "觀察期滿") for row in exported] == list(exp.trace)
    late = next(row for row in exported if float(row[1]) == 4.)
    assert float(late[2]) == pytest.approx(3.63365, abs=1e-5)
    lo = max(t for t, failed in exp.trace if not failed)
    hi = min(t for t, failed in exp.trace if failed)
    clear, = [row for row in exported if float(row[1]) == lo]
    stop, = [row for row in exported if float(row[1]) == hi]
    assert float(clear[2]) == 24 and clear[3] == "觀察期滿"
    assert float(stop[2]) == pytest.approx(5.01255, abs=1e-4) and stop[3] == "壓力"
    assert str(lo) in exp.conclusion and str(hi) in exp.conclusion


def test_recovery_slope_immediately_after_switch():
    exp = experiments.recovery(1e6, 400)
    p = t2.T2Params()
    assert [row[0] for row in exp.heat_balance] == [2, 3.5]
    for (hour, qg, qr, rate), (_, time, temp, _) in zip(exp.heat_balance, exp.curves[1:]):
        i = np.searchsorted(time, hour)
        assert qr == pytest.approx(1e6 * (temp[i] - p.Ta))
        assert rate == pytest.approx((qg - qr) / p.sum_NCp)
        assert np.sign(rate) == np.sign(temp[i+1] - temp[i])
    assert [row[3] for row in exp.heat_balance] == pytest.approx([-6.23, 9.74], abs=.005)


def test_no_recovery_has_no_switch_balance():
    exp = experiments.recovery(0, 400)
    assert not exp.heat_balance
    assert all("恢復" not in name for name, *_ in exp.curves)
    assert len(exp.trials) == 1 and exp.trials[0].failed
    assert not views.t2(0, 400, 2, 0).cursor["phase"]["switch"]
    # 要求切換時已到終點，不可把尚未發生的事件畫成已恢復。
    stopped = views.t2(0, 400, 3.65, 1e6).cursor
    assert stopped["time"][-1] < 3.65 and not stopped["phase"]["switch"]
    assert not np.isfinite(stopped["events"]["恢復冷卻"])


def test_rounded_and_selectable_feed_are_reintegrated_and_exported():
    r = DEMO_SEMIBATCH
    view = views.feed_rate(r, 373.15, 400)
    rounded, selected = view.feed_checks
    assert rounded.hours == 1.13 and selected.hours == 1.15
    assert not rounded.meets_limit and selected.meets_limit
    assert [rounded.margin_K, selected.margin_K] == pytest.approx([-.091614, .377504], abs=1e-6)
    data = rows(experiments.feed_checks_csv(r, view.feed_checks, 373.15, 400))
    assert len(data) == 3 and all(len(row) == len(data[0]) for row in data)
    for row in data[1:]:
        hours, q, peak, margin = map(float, row[1:5])
        assert q * hours == pytest.approx(r.V_feed)
        assert margin == pytest.approx(min(map(float, row[6:8])) - peak)
        assert peak == pytest.approx(semibatch.simulate_semibatch(r, hours * 3600).MTSR_max)


def test_non_monotone_grid_can_reject_both_candidates(monkeypatch):
    # 狹窄可行區間，往上取整也可能再次超限。
    def simulate(_, seconds):
        return SimpleNamespace(MTSR_max=350 + (seconds/3600 - 1.134)**2 - 1e-6)

    monkeypatch.setattr(semibatch, "simulate_semibatch", simulate)
    fs = SimpleNamespace(feasible=True, t_feed_min_h=1.133, T_limit=350)
    checks = semibatch.check_feed_settings(DEMO_SEMIBATCH, fs)
    assert len(checks) == 2 and not any(x.meets_limit for x in checks)
    assert views.margin_text(checks[0].margin_K).startswith("-")
    assert float(views.margin_text(checks[0].margin_K)) < 0


def test_feed_beyond_controls_never_invents_a_slider_choice():
    fs = SimpleNamespace(feasible=True, t_feed_min_h=12.071, T_limit=350)
    check, = semibatch.check_feed_settings(DEMO_SEMIBATCH, fs)
    assert check.hours == 12.07
    assert not semibatch.check_feed_settings(DEMO_SEMIBATCH, SimpleNamespace(feasible=False))


def test_changed_inputs_invalidate_manual_actions(monkeypatch):
    monkeypatch.setattr(app, "ctx", SimpleNamespace(triggered_id="sb-MTT"))
    assert "請重新計算" in app.feed_action(1).children
    monkeypatch.setattr(app, "ctx", SimpleNamespace(triggered_id={"type": "ps", "name": "m-Tcr"}))
    body, _ = app.map_action(1, [300, 340], [1000, 3500])
    assert "map-idle" in body[0].className


def test_nonfinite_control_inputs_clear_the_result():
    assert not app.valid_feed([6.48, 80, 200, 1500, 3, 2000, 1, 6000, 320, 318, 298, np.inf, 400])
    assert app.t2_view(np.inf, 400, 2, 1e6)[0][0].className == "msg msg--alarm"
    assert app.stoessel_view(80, 217, 2, 1, np.nan, 80, 200, .5)[0][0].className == "msg msg--alarm"
