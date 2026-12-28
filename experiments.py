"""構想書兩組控制變因實驗。計算端只接收不可變參數，輸出可供 Dash 或腳本使用。"""
from dataclasses import dataclass
from functools import lru_cache
import csv
import io

import numpy as np

from runaway import t2
from runaway._checks import finite_number, nonnegative, positive
from runaway.semibatch import simulate_semibatch
from runaway.stoessel import assess


@dataclass
class Experiment:
    columns: tuple
    rows: list
    curves: list
    axes: tuple
    conclusion: str
    settings: str
    trials: tuple[t2.RestoreTrial, ...] = ()
    heat_balance: tuple = ()
    csv_settings: str = ""

    @property
    def trace(self):
        return tuple((obs.request_h, obs.failed) for obs in self.trials)

    def trials_csv(self):
        """每列對應一次實際積分。要求恢復的時間可能晚於停止時間。"""
        buf = io.StringIO()
        writer = csv.writer(buf)
        writer.writerow(["次序", "要求恢復 (h)", "實際終點 (h)", "停止原因", "條件"])
        for i, obs in enumerate(self.trials, 1):
            writer.writerow([i, obs.request_h, obs.end_h, obs.cause or "觀察期滿", self.settings])
        return "\ufeff" + buf.getvalue()

    def csv(self):
        """輸出原始時間點，保留不同步長與終止位置。"""
        buf = io.StringIO()
        writer = csv.writer(buf)
        writer.writerow(["情境", "時間 (h)", *self.axes, "條件"])
        for name, time, left, right in self.curves:
            writer.writerows((name, x, a, b, self.csv_settings or self.settings) for x, a, b in zip(time, left, right))
        return "\ufeff" + buf.getvalue()


@lru_cache(maxsize=16)
def recovery(ua, psig):
    """固定起始失冷、破裂片設定及恢復能力，三情境與二分搜尋都觀察到 24 h。"""
    nonnegative(ua=ua, psig=psig)
    p = t2.T2Params(UA_restore=ua, P_set=t2.psig_to_atm_abs(psig))
    window = t2.restore_window(ua, p)
    lo, hi = window.last_clear, window.first_failure
    if ua == 0:
        detail = "恢復後 UA 仍為 0，三組都維持失冷，無法比較恢復時機。"
    elif lo is None:
        detail = "即使立即恢復，24 h 內仍觸發停止條件。搜尋範圍內沒有可行時刻。"
    elif hi is None:
        detail = "延至 4 h 恢復仍未觸發停止條件，搜尋範圍內未找到界線。"
    else:
        detail = (f"第 {lo} h 恢復，24 h 內未觸發停止條件。延至第 {hi} h 則觸發。"
                  f"兩次試算相差 {(hi-lo)*3600:.2f} 秒。")
    result = Experiment(("恢復時刻", "最高溫度 (K)", "最高壓力 (atm)", "破裂片開啟 (h)", "容器停止條件"),
                        [], [], ("溫度 (K)", "壓力 (atm)"), detail,
                        f"初始 UA = 0，恢復後 UA = {ua:,} J/(h·K)，破裂片 {psig} psig，觀察 24 h",
                        window.observations)
    balances = []
    for tr, label in [(np.inf, "完全失冷"), (2., "2 h 恢復"), (3.5, "3.5 h 恢復")]:
        if ua == 0 and np.isfinite(tr):
            label = f"{tr:g} h 仍失冷"
        r = t2.simulate_t2(p.with_(t_restore=tr), t_end=24, max_step=0.005 if np.isinf(tr) else 0.05)
        if r.diverged:
            raise RuntimeError("積分未收斂，請重新檢查情境")
        event = "24 h 內未達"
        if r.exploded:
            event = f"{r.t_rupture:.7f} h · {r.stop_cause}"
        # 積分器在冷卻切換點分段。取切換後右導數，不由圖上兩個取樣點估算。
        if ua > 0 and tr < r.t[-1]:
            idx = np.searchsorted(r.t, tr)
            if r.t[idx] != tr:
                raise RuntimeError("曲線未保留冷卻切換點")
            qg, qr = r.heat_rates()
            balances.append((tr, qg[idx], qr[idx], (qg[idx] - qr[idx]) / p.sum_NCp))
        disk = f"{r.t_disk_burst:.7f}" if np.isfinite(r.t_disk_burst) else "未開啟"
        result.rows.append((label, f"{r.T.max():.2f}", f"{r.P.max():.2f}", disk, event))
        result.curves.append((label, r.t, r.T, r.P))
    result.heat_balance = tuple(balances)
    return result


def margin_text(margin, decimals=3):
    """顯示精度不足時改用科學記號，避免把微小超限寫成負零。"""
    text = f"{margin:+.{decimals}f}"
    return f"{margin:+.{decimals}e}" if margin and float(text) == 0 else text


@lru_cache(maxsize=16)
def dosing(reactor, mtt, td24):
    positive(MTT=mtt, TD24=td24)
    limit = min(mtt, td24)
    result = Experiment(("進料時間", "流率 (m³/h)", "最大累積度", "最大 MTSR (K)", "距上限 (K)", "分級"),
                        [], [], ("累積度 (%)", "MTSR (K)"), "",
                        f"固定進料 {reactor.V_feed:g} m³，夾套 {reactor.Tc:g} K，MTT {mtt:g} K，TD24 {td24:g} K")
    # 畫面維持簡短，曲線檔則保留重跑這組比較所需的輸入與單位。
    r = reactor
    result.csv_settings = (
        f"V0={r.V0} m³, CA0={r.CA0} mol/m³, Vf={r.V_feed} m³, CBf={r.CBf} mol/m³, "
        f"T0={r.T0} K, Tc={r.Tc} K, Tf={r.T_feed} K, UA/V={r.UA_V} W/(m³ K), "
        f"A={r.kinetics.A} m³/(mol s), E={r.kinetics.E} J/mol, ΔH={r.dH} J/mol, "
        f"ρcp={r.rho_cp} J/(m³ K), MTT={mtt} K, TD24={td24} K, t_end=4 h"
    )
    peaks = []
    for hours in (0.5, 2.):
        r = simulate_semibatch(reactor, hours * 3600, t_post=(4-hours)*3600)
        cls = assess(reactor.T0, r.MTSR_max, mtt, td24).criticality
        name = f"{hours:g} h"
        result.rows.append((name, f"{r.q*3600:.3f}", f"{100*r.X_ac_max:.1f}%",
                            f"{r.MTSR_max:.1f}", margin_text(limit-r.MTSR_max, 2), f"Class {cls}"))
        result.curves.append((name, r.t / 3600, 100*r.accumulation, r.MTSR))
        peaks.append(r.MTSR_max)
    result.conclusion = (f"兩組皆觀察 4 h。進料由 2 h 縮至 30 分鐘，流率變為 4 倍，"
                         f"最大 MTSR 變化 {peaks[0]-peaks[1]:+.1f} K。距上限為負值代表超限。")
    return result


@dataclass(frozen=True)
class TimeEstimate:
    """讀值誤差與兩個數值區間合併後的時間估計。"""
    earliest_h: float
    latest_h: float
    margin_low_min: float
    margin_high_min: float

    @property
    def position(self):
        if self.margin_low_min > 0:
            return "界線之前"
        if self.margin_high_min < 0:
            return "界線之後"
        return "與界線重疊"


def feed_checks_csv(reactor, checks, mtt, td24):
    """保留未捨入的代回結果及重做試算所需的輸入，單位寫在欄名。"""
    buf = io.StringIO()
    writer = csv.writer(buf)
    writer.writerow(["時間取法", "進料 (h)", "流率 (m³/h)", "最大 MTSR (K)", "距上限 (K)", "判讀",
                     "MTT (K)", "TD24 (K)", "A (m³/mol/s)", "E (J/mol)", "ΔH (J/mol)", "UA/V (W/m³/K)",
                     "V0 (m³)", "CA0 (mol/m³)", "Vf (m³)", "CBf (mol/m³)", "ρcp (J/m³/K)",
                     "T0 (K)", "Tc (K)", "Tf (K)"])
    r = reactor
    for x in checks:
        writer.writerow([x.label, x.hours, x.flow_m3_h, x.peak_K, x.margin_K, "未超限" if x.meets_limit else "超限",
                         mtt, td24, r.kinetics.A, r.kinetics.E, r.dH, r.UA_V, r.V0, r.CA0, r.V_feed, r.CBf,
                         r.rho_cp, r.T0, r.Tc, r.T_feed])
    return "\ufeff" + buf.getvalue()


def infer_time(time, temperature, trace, observed, error):
    """只適用於固定初始條件的完全失冷升溫段。以外側取樣點夾住讀值，不外插。"""
    t, temp = np.asarray(time, dtype=float), np.asarray(temperature, dtype=float)
    if (t.ndim != 1 or t.shape != temp.shape or t.size < 2 or not np.isfinite([t, temp]).all()
            or not np.all(np.diff(t) > 0) or not np.all(np.diff(temp) > 0)):
        raise ValueError("基準曲線未嚴格遞增，無法以溫度唯一反推時間。")
    if not finite_number(observed) or not finite_number(error) or error < 0:
        raise ValueError("請填入有限的溫度和非負的誤差。")
    lower, upper = observed - error, observed + error
    if lower < temp[0] or upper > temp[-1]:
        raise ValueError(f"讀值含誤差超出基準曲線範圍（約 {temp[0]:.2f} 至 {temp[-1]:.2f} K），不外插。")
    # 一次走訪才能接受生成器。每一筆試算都要有效，包含非界線端點。
    lo = hi = None
    for h, failed in trace:
        if not finite_number(h) or h < 0 or not isinstance(failed, (bool, np.bool_)):
            raise ValueError("恢復試算須提供有限非負時間及布林判定。")
        if failed:
            hi = h if hi is None else min(hi, h)
        else:
            lo = h if lo is None else max(lo, h)
    if lo is None or hi is None or not lo < hi:
        raise ValueError("搜尋未夾住恢復界線，無法估算剩餘時間。")
    start = float(t[np.searchsorted(temp, lower, side="right") - 1])
    end = float(t[np.searchsorted(temp, upper, side="left")])
    return TimeEstimate(start, end, (lo-end)*60, (hi-start)*60)
