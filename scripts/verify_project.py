"""Recalculate the four proposal experiments. Exit nonzero if a check fails."""
from dataclasses import asdict
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import experiments  # noqa: E402
from runaway import batch, semibatch, sensitivity, t2  # noqa: E402
from runaway.demo import DEMO_REACTOR, DEMO_SEMENOV, DEMO_SEMIBATCH  # noqa: E402
from runaway.semenov import exact_critical_rise  # noqa: E402
from runaway.stoessel import assess  # noqa: E402


def check(condition, message):
    if not condition:
        raise ValueError(message)


def tangent_and_batch():
    tc, t = DEMO_SEMENOV.critical_point()
    err = abs(t - tc - exact_critical_rise(tc, DEMO_REACTOR.kinetics.E))
    check(err < 1e-7, "Semenov tangent")
    peaks = [batch.simulate(DEMO_REACTOR.with_(Tc=x), x, 5*3600).T_max for x in (330, 345)]
    check(peaks[1] - peaks[0] > 50, "batch temperature contrast")
    return dict(Tc_critical_K=tc, tangent_error_K=err, Tc_K=[330, 345], peak_K=peaks)


def cooling():
    exp = experiments.recovery(1e6, 400)
    _, times, temp, _ = exp.curves[0]
    ends = [float(c[1][-1]) for c in exp.curves]
    check(ends[0] < ends[2] < ends[1] == 24, "T2 scenario order")
    lo = max(h for h, failed in exp.trace if not failed)
    hi = min(h for h, failed in exp.trace if failed)
    check(0 < hi-lo <= .001, "restoration bracket width")
    p = t2.T2Params(P_set=t2.psig_to_atm_abs(400), UA_restore=1e6)
    for at, failed in [(lo, False), (hi, True)]:
        r = t2.simulate_t2(p.with_(t_restore=at), t_end=24, max_step=.02, rtol=1e-9)
        check(not r.diverged and r.exploded == failed, f"refined endpoint at {at} h")
    check(len(exp.heat_balance) == 2 and exp.heat_balance[0][-1] < 0 < exp.heat_balance[1][-1],
          "opposite temperature derivatives after cooling is restored")
    delayed = next(trial for trial in exp.trials if trial.request_h == hi)
    check(delayed.end_h > 4 and delayed.cause == "壓力", "late failure outside the four-hour chart")
    ref = t2.simulate_t2(p, max_step=.001, rtol=1e-9)
    check(not ref.diverged and ref.exploded, "refined loss of cooling")
    # Integral of the adiabatic heat balance, expressed in K.
    balance = ref.T-p.T0 + p.V0*(p.dH1*(p.CA0-ref.CA) + p.dH2*(p.CS0-ref.CS))/p.sum_NCp
    residual = float(np.max(np.abs(balance)))
    check(residual < 1e-6, "adiabatic heat balance")
    readings = []
    for reading, position in [(484, "界線之前"), (488.94, "與界線重疊"), (490, "界線之後")]:
        estimate = experiments.infer_time(times, temp, exp.trace, reading, .1)
        a, b = np.interp([reading-.1, reading+.1], ref.T, ref.t)
        check(estimate.earliest_h <= a <= b <= estimate.latest_h, "refined temperature interval")
        check(estimate.position == position, "position relative to restoration bracket")
        readings.append(dict(K=reading, error_K=.1, **asdict(estimate), position=position))
    return dict(UA_restore_J_per_h_K=1e6, disk_psig=400, restore_h=[None, 2, 3.5],
                end_h=ends, peak_K=[max(c[2]) for c in exp.curves], peak_atm=[max(c[3]) for c in exp.curves],
                trial_endpoints=[asdict(trial) for trial in exp.trials],
                switch_balance=[dict(restore_h=h, Qg_J_per_h=qg, Qr_J_per_h=qr, slope_K_per_h=rate)
                                for h, qg, qr, rate in exp.heat_balance],
                bracket_h=[lo, hi], trials_h_and_failed=exp.trace, max_energy_residual_K=residual,
                readings=readings)


def sensitivity_and_class():
    tc = np.arange(320., 356., 2.)
    c0 = np.array([1800., 2200.])
    peaks = sensitivity.t_max_grid(DEMO_REACTOR, float, tc, c0, 5*3600)
    bd = sensitivity.safety_boundary(tc, c0, peaks)
    check(np.all(np.isfinite(bd)) and bd[0, 1] > bd[1, 1], "interior sensitivity peaks")
    p = t2.T2Params()
    m = p.T0 + t2.metalation_dT_ad(p)
    td = t2.decomposition_td24(p)
    classes = [assess(p.T0, m, mtt, td).criticality for mtt in (433, 493.2)]
    check(classes == [4, 5], "Stoessel ordering")
    return dict(Tc_step_K=2, C0_mol_m3_and_peak_Tc_K=bd.tolist(), MTSR_K=m, TD24_K=td,
                illustrative_MTT_K=[433, 493.2], classes=classes)


def dosing():
    r = DEMO_SEMIBATCH
    limit = 373.15
    fs = semibatch.max_safe_feed_rate(r, limit)
    check(fs.feasible and fs.MTSR_max <= limit, "feed root")
    rows = []
    for h in (.5, 2., 1.13, 1.15):
        res = semibatch.simulate_semibatch(r, h*3600, t_post=(4-h)*3600, n_eval=1600, rtol=1e-9)
        residual = float(np.max(np.abs(res.nA-res.nB-r.n_A0+r.CBf*(res.V-r.V0))))
        check(residual < 1e-6 and abs(res.V[-1]-r.V_final) < 1e-9, "semi-batch mass and volume")
        rows.append(dict(feed_h=h, peak_MTSR_K=res.MTSR_max, peak_accumulation=res.X_ac_max,
                         stoessel_class=assess(r.T0, res.MTSR_max, limit, 400).criticality,
                         max_mole_residual_mol=residual))
    check([x["peak_MTSR_K"] > limit for x in rows] == [True, False, True, False], "feed rounding")
    # 與上方固定 4 h、較細網格的獨立重算核對，避免顯示取整造成誤判。
    settings = semibatch.check_feed_settings(r, fs)
    check(len(settings) == 2, "two feed settings")
    for setting, profile in zip(settings, rows[2:]):
        check(setting.hours == profile["feed_h"] and
              abs(setting.peak_K - profile["peak_MTSR_K"]) < 1e-4 and
              setting.meets_limit == (profile["peak_MTSR_K"] <= limit), "feed setting cross-check")
    return dict(limit_K=limit, feed_volume_m3=r.V_feed, boundary_h=fs.t_feed_min_h,
                flow_m3_h=fs.q_max_m3_per_h, profiles=rows,
                feed_checks=[dict(**asdict(x), margin_K=x.margin_K, meets_limit=x.meets_limit) for x in settings])


def main():
    results = {}
    for fn in (tangent_and_batch, cooling, sensitivity_and_class, dosing):
        results[fn.__name__] = fn()
        print("PASS", fn.__name__, flush=True)
    out = ROOT / "docs" / "verification.json"
    out.write_text(json.dumps(results, indent=2, ensure_ascii=False, allow_nan=False,
                              default=lambda scalar: scalar.item()) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main()
