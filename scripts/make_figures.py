"""產生 README 使用的所有圖表與數值結果（docs/figures/*.png、docs/results.json）。

執行：python scripts/make_figures.py            （在專案根目錄，全部重算，約 2 分鐘）
      python scripts/make_figures.py semibatch  （只重算指定部分，其餘沿用既有 results.json）
"""

import json
import logging
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from runaway import plots, t2  # noqa: E402
from runaway.demo import DEMO_REACTOR, DEMO_SEMENOV, DEMO_SEMIBATCH, DEMO_SEMIBATCH_MTT, DEMO_SEMIBATCH_TD24  # noqa: E402
from runaway.semibatch import max_safe_feed_rate, mtsr_max_vs_feed_time, simulate_semibatch  # noqa: E402
from runaway.semenov import approx_critical_rise  # noqa: E402
from runaway.sensitivity import safety_boundary, t_max_grid  # noqa: E402
from runaway.stoessel import antoine_boiling_point, assess  # noqa: E402

FIG = ROOT / "docs" / "figures"
DIGLYME_ANTOINE = (4.87223, 1922.137, -38.063)  # NIST WebBook，log10(P/bar)=A-B/(T+C)，286–433 K
log = logging.getLogger("make_figures")


def save(fig, name):
    path = FIG / name
    fig.savefig(path, dpi=200)
    plots.plt.close(fig)
    log.info("saved %s", path.relative_to(ROOT))


def semenov_part(results):
    Tc_crit, T_cr = DEMO_SEMENOV.critical_point()
    results["semenov"] = {
        "Tc_crit_K": Tc_crit,
        "T_cr_K": T_cr,
        "rise_exact_K": T_cr - Tc_crit,
        "rise_approx_K": approx_critical_rise(Tc_crit, DEMO_SEMENOV.kinetics.E),
        "psi_at_critical": DEMO_SEMENOV.semenov_number(Tc_crit),
    }
    fig = plots.semenov_diagram(DEMO_SEMENOV, [("subcritical", Tc_crit - 6), ("critical", Tc_crit), ("supercritical", Tc_crit + 6)], (310, 375))
    save(fig, "semenov.png")


def batch_part(results):
    save(plots.batch_profiles(DEMO_REACTOR, [325, 330, 335, 338, 340, 345], 5 * 3600), "batch_profiles.png")


def map_part(results):
    Tcs = np.linspace(315, 360, 91)
    C0s = np.linspace(1000, 3000, 11)
    start = time.perf_counter()
    Tmax = t_max_grid(DEMO_REACTOR, lambda Tc: Tc, Tcs, C0s, 5 * 3600)
    boundary = safety_boundary(Tcs, C0s, Tmax)
    sem = np.array([(c, replace(DEMO_SEMENOV, C=c).critical_point()[0]) for c in C0s])
    results["safety_map"] = {
        "grid": f"{len(C0s)} x {len(Tcs)}",
        "elapsed_s": time.perf_counter() - start,
        "boundary_C0_Tc": boundary.tolist(),
        "semenov_C0_Tc": sem.tolist(),
    }
    save(plots.safety_map(Tcs, C0s, Tmax, boundary, sem), "safety_map.png")
    save(plots.sensitivity_curves(Tcs, C0s, Tmax, [0, 5, 10]), "sensitivity.png")


def solver_part(results):
    """三種方法使用同一組破裂片切換與容器停止事件，跨段加總成本。"""
    rows = []
    for method in ("RK45", "Radau", "BDF"):
        start = time.perf_counter()
        sol = t2.simulate_t2(method=method, rtol=1e-6, atol=1e-8, max_step=np.inf, disk_first_step=1e-8)
        if sol.diverged or not (0 < sol.t_disk_burst < sol.t_rupture < np.inf):
            raise RuntimeError(f"{method} 未完整解析兩個事件")
        rows.append({"method": method, "nfev": sol.nfev, "steps": sol.steps,
                     "wall_time_s": time.perf_counter() - start, "t_disk_h": sol.t_disk_burst,
                     "t_stop_h": sol.t_rupture})
    results["solver_comparison_t2"] = rows


def t2_part(results):
    p = t2.T2Params()
    base = t2.simulate_t2(p)
    TD24 = t2.decomposition_td24(p)
    save(plots.t2_reconstruction(base, TD24), "t2_reconstruction.png")

    ua_c = t2.critical_UA(p)
    near = t2.simulate_t2(p.with_(UA=ua_c * 1.001), t_end=24.0, max_step=0.05)
    plateau = float(near.T.max())
    save(plots.t2_reconstruction(near, TD24), "t2_critical_cooling.png")

    UA_list = np.geomspace(1.2 * ua_c, 1e7, 9)
    latest = [t2.latest_restore_time(u, p) for u in UA_list]
    save(plots.restore_curve(UA_list, latest, ua_c), "t2_restore.png")

    half = t2.simulate_t2(p.with_(V0=2000.0, sum_NCp=p.sum_NCp / 2, VH=7000.0))
    low_disk = t2.simulate_t2(p.with_(P_set=t2.psig_to_atm_abs(75)))

    dTad = t2.metalation_dT_ad(p)
    cases = []
    stoessel_rows = []
    for label, psig in (("open vessel (0 psig)", 0.0), ("normal op. 50 psig", 50.0), ("disk 75 psig", 75.0)):
        P_bar = t2.psig_to_atm_abs(psig) * 1.01325
        MTT = float(antoine_boiling_point(P_bar, *DIGLYME_ANTOINE))
        a = assess(p.T0, p.T0 + dTad, MTT, TD24)
        cases.append((label, a))
        stoessel_rows.append({"case": label, "P_bar": P_bar, "MTT_K": MTT, "class": a.criticality})
    save(plots.stoessel_diagram(cases), "t2_stoessel.png")

    results["t2"] = {
        "base": {"t_decomp_onset_h": base.t_decomp_onset, "t_disk_burst_h": base.t_disk_burst,
                 "t_rupture_h": base.t_rupture, "T_max_K": float(base.T.max()), "P_max_atm": float(base.P.max())},
        "metalation_dT_ad_K": dTad,
        "MTSR_K": p.T0 + dTad,
        "TD24_decomposition_K": TD24,
        "critical_UA_J_per_h_K": ua_c,
        "plateau_T_at_critical_UA_K": plateau,
        "semenov_UA_estimate": t2.semenov_UA_estimate(p, plateau),
        "restore": [{"UA": float(u), "latest_restore_h": float(t)} for u, t in zip(UA_list, latest)],
        "half_batch": {"t_rupture_h": half.t_rupture, "diverged": half.diverged,
                       "last_t_h": half.t[-1], "last_P_atm": half.P[-1], "last_T_K": half.T[-1]},
        "disk_75psig": {"P_set_atm": t2.psig_to_atm_abs(75), "t_disk_burst_h": low_disk.t_disk_burst, "t_rupture_h": low_disk.t_rupture},
        "stoessel": stoessel_rows,
    }


def semibatch_part(results):
    r = DEMO_SEMIBATCH
    limits = {"MTT": DEMO_SEMIBATCH_MTT, "TD24": DEMO_SEMIBATCH_TD24}
    T_limit = min(limits.values())
    fs = max_safe_feed_rate(r, T_limit)
    grid = np.asarray(fs.scan)
    Tcs = np.arange(298.15, 353.16, 5.0)
    t_feed_Tc = 2 * 3600.0
    tc_rows = np.array([(Tc, *mtsr_max_vs_feed_time(r.with_(Tc=Tc), [t_feed_Tc])[0, 1:]) for Tc in Tcs])
    profiles = [simulate_semibatch(r, h * 3600) for h in (0.25, 1.0, fs.t_feed_min_h, 4.0)]
    save(plots.semibatch_profiles(profiles, limits), "semibatch_profiles.png")
    save(plots.feed_safety(grid, limits, fs, (tc_rows[:, 0], tc_rows[:, 1], tc_rows[:, 3], t_feed_Tc / 3600)), "semibatch_feed_safety.png")
    results["semibatch"] = {
        "dT_ad_K": r.dT_ad,
        "T_mix_K": r.T_mix,
        "batch_MTSR_K": r.batch_MTSR,
        "T_limit_K": T_limit,
        "t_feed_min_h": fs.t_feed_min_h,
        "q_max_m3_per_h": fs.q_max_m3_per_h,
        "MTSR_max_at_limit_K": fs.MTSR_max,
        "profiles": [{"t_feed_h": p.t_feed / 3600, "MTSR_max_K": p.MTSR_max, "T_max_K": p.T_max, "X_ac_max": p.X_ac_max,
                      "final_conversion": float(p.conversion[-1])} for p in profiles],
        "feed_grid": [{"t_feed_h": row[0] / 3600, "MTSR_max_K": row[1], "T_max_K": row[2], "X_ac_max": row[3]} for row in grid],
        "Tc_scan_feed_2h": [{"Tc_K": row[0], "MTSR_max_K": row[1], "T_max_K": row[2], "X_ac_max": row[3]} for row in tc_rows],
    }


PARTS = {"semenov": semenov_part, "batch": batch_part, "map": map_part, "solver": solver_part, "t2": t2_part, "semibatch": semibatch_part}


def json_ready(value):
    """用 JSON null 表示未觀察到的事件，搭配 diverged 區別計算失敗。"""
    if isinstance(value, dict):
        return {k: json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(v) for v in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return None
    return value


def main(names):
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    FIG.mkdir(parents=True, exist_ok=True)
    out = ROOT / "docs" / "results.json"
    unknown = [n for n in names if n not in PARTS]
    if unknown:
        raise SystemExit(f"未知的部分：{unknown}；可用：{list(PARTS)}")
    results = json.loads(out.read_text(encoding="utf-8")) if names and out.exists() else {}
    for name in names or PARTS:
        start = time.perf_counter()
        PARTS[name](results)
        log.info("%s done in %.1f s", name, time.perf_counter() - start)
    payload = json.dumps(json_ready(results), allow_nan=False, indent=2, ensure_ascii=False, default=float)
    out.write_text(payload + "\n", encoding="utf-8", newline="\n")
    log.info("saved %s", out.relative_to(ROOT))


if __name__ == "__main__":
    main(sys.argv[1:])
