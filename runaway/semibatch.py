"""半批次（semi-batch）反應器：進料控制、反應物累積與最大安全進料速率。

反應 A + B → P，A 預先置於槽內，B 以定體積流率 q 進料 t_feed 秒；速率 r = k(T)·C_A·C_B。

    dn_A/dt = -r·V
    dn_B/dt = q·C_Bf - r·V              （t < t_feed，之後 q = 0）
    dV/dt   = q
    ρc_p·V·dT/dt = q·ρc_p·(T_f - T) + (-ΔH)·r·V - (UA/V)·V·(T - T_c)

Stoessel 的累積度概念：若在時間 t 冷卻失效並停止進料，槽內已累積、尚未反應的
限量反應物 min(n_A, n_B) 會全部絕熱反應，可達到的溫度為

    MTSR(t) = T(t) + (-ΔH)·min(n_A, n_B) / (ρc_p·V(t))
    X_ac(t) = min(n_A, n_B) / n_lim         （n_lim 為整批的限量反應物量）

進料加快可能增加累積量及 MTSR，單調性並無保證。程式以取樣配合求根估算
max_t MTSR(t) 不超過設定上限（MTT 與 TD24 中較低者）時的第一個可行流率邊界。
參考：F. Stoessel, Thermal Safety of Chemical Processes (Wiley-VCH)，半批次反應器一章。
"""

from dataclasses import dataclass, replace
from decimal import Decimal, ROUND_CEILING, ROUND_HALF_UP

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from ._checks import check_samples, nonnegative, positive, require_finite
from .kinetics import Arrhenius

SECONDS_PER_HOUR = 3600.0


@dataclass(frozen=True)
class SemiBatchReactor:
    kinetics: Arrhenius  # 二級反應，A 的單位 m^3/(mol·s)
    dH: float  # J/mol（放熱為負）
    rho_cp: float  # J/(m^3·K)，進料與槽內相同
    V0: float  # 起始液量 m^3
    CA0: float  # 起始 A 濃度 mol/m^3
    V_feed: float  # 進料總體積 m^3
    CBf: float  # 進料中 B 的濃度 mol/m^3
    UA_V: float  # 單位液體體積的熱傳 UA/V, W/(m^3·K)（夾套面積隨液量增加）
    Tc: float  # 夾套冷卻介質溫度 K
    T_feed: float  # 進料溫度 K
    T0: float  # 起始溫度 K

    def with_(self, **changes):
        return replace(self, **changes)

    @property
    def n_A0(self):
        return self.CA0 * self.V0

    @property
    def n_B_total(self):
        return self.CBf * self.V_feed

    @property
    def n_lim(self):
        return min(self.n_A0, self.n_B_total)

    @property
    def V_final(self):
        return self.V0 + self.V_feed

    @property
    def dT_ad(self):
        """整批反應物全部累積時（等同批次操作）的絕熱溫升，以最終液量計。"""
        return -self.dH * self.n_lim / (self.rho_cp * self.V_final)

    @property
    def T_mix(self):
        """起始液與全部進料瞬間混合（尚未反應）的溫度。"""
        return (self.V0 * self.T0 + self.V_feed * self.T_feed) / self.V_final

    @property
    def batch_MTSR(self):
        """批次極限：全部 B 一次加入、冷卻立即失效時的 MTSR = T_mix + ΔT_ad。"""
        return self.T_mix + self.dT_ad

    def rhs(self, t, y, q):
        nA, nB, V, T = y
        nA, nB = max(nA, 0.0), max(nB, 0.0)
        rV = self.kinetics.k(T) * nA * nB / V  # r·V = k·(nA/V)·(nB/V)·V
        dnA = -rV
        dnB = q * self.CBf - rV
        dV = q
        dT = (q * self.rho_cp * (self.T_feed - T) + (-self.dH) * rV - self.UA_V * V * (T - self.Tc)) / (self.rho_cp * V)
        return [dnA, dnB, dV, dT]


@dataclass
class SemiBatchResult:
    reactor: SemiBatchReactor
    t: np.ndarray  # s
    nA: np.ndarray
    nB: np.ndarray
    V: np.ndarray
    T: np.ndarray
    t_feed: float  # s

    @property
    def q(self):
        """進料體積流率 m^3/s。"""
        return self.reactor.V_feed / self.t_feed

    @property
    def accumulation(self):
        return np.minimum(np.clip(self.nA, 0, None), np.clip(self.nB, 0, None)) / self.reactor.n_lim

    @property
    def MTSR(self):
        r = self.reactor
        n_acc = np.minimum(np.clip(self.nA, 0, None), np.clip(self.nB, 0, None))
        return self.T + (-r.dH) * n_acc / (r.rho_cp * self.V)

    @property
    def MTSR_max(self):
        return float(np.max(self.MTSR))

    @property
    def T_max(self):
        return float(np.max(self.T))

    @property
    def X_ac_max(self):
        return float(np.max(self.accumulation))

    @property
    def conversion(self):
        """限量反應物的轉化率。"""
        r = self.reactor
        return (r.n_A0 - self.nA) / r.n_lim


def simulate_semibatch(reactor, t_feed, t_post=None, rtol=1e-8, n_eval=400):
    """模擬進料期 [0, t_feed] 與進料後的反應期 [t_feed, t_feed + t_post]；兩段分開積分以處理進料的不連續。"""
    positive(t_feed=t_feed, rtol=rtol)
    t_post = t_post if t_post is not None else max(t_feed, 2 * SECONDS_PER_HOUR)
    nonnegative(t_post=t_post, UA_V=reactor.UA_V, E=reactor.kinetics.E)
    positive(V0=reactor.V0, V_feed=reactor.V_feed, CA0=reactor.CA0, CBf=reactor.CBf,
             T0=reactor.T0, Tc=reactor.Tc, T_feed=reactor.T_feed, rho_cp=reactor.rho_cp,
             A=reactor.kinetics.A, n_A0=reactor.n_A0, n_B_total=reactor.n_B_total)
    require_finite(dH=reactor.dH, t_end=t_feed + t_post)
    check_samples(n_eval)
    q = reactor.V_feed / t_feed
    scale_n = max(reactor.n_A0, reactor.n_B_total)
    atol = [1e-9 * scale_n, 1e-9 * scale_n, 1e-12, 1e-8]
    y0 = [reactor.n_A0, 0.0, reactor.V0, reactor.T0]
    pieces = []
    segments = [(0.0, t_feed, q)]
    if t_post > 0:
        segments.append((t_feed, t_feed + t_post, 0.0))
    for t0, t1, qq in segments:
        sol = solve_ivp(reactor.rhs, (t0, t1), y0, method="Radau", args=(qq,), rtol=rtol, atol=atol, dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        t_eval = np.unique(np.concatenate([np.linspace(t0, t1, n_eval), sol.t]))
        # 分段交界只保留一次。t_post=0 時不建立零長度的積分段。
        if pieces:
            t_eval = t_eval[1:]
        pieces.append((t_eval, sol.sol(t_eval)))
        y0 = sol.y[:, -1]
    t = np.concatenate([part[0] for part in pieces])
    Y = np.concatenate([part[1] for part in pieces], axis=1)
    if not np.isfinite(Y).all() or not np.all(np.diff(t) > 0):
        raise RuntimeError("積分結果不完整，請檢查進料條件。")
    return SemiBatchResult(reactor=reactor, t=t, nA=Y[0], nB=Y[1], V=Y[2], T=Y[3], t_feed=t_feed)


def mtsr_max_vs_feed_time(reactor, t_feeds, **kwargs):
    """對一組進料時間計算整個操作期間的最大 MTSR（以及正常操作時的最高溫度）。"""
    rows = []
    for tf in np.atleast_1d(t_feeds):
        res = simulate_semibatch(reactor, float(tf), **kwargs)
        rows.append((float(tf), res.MTSR_max, res.T_max, res.X_ac_max))
    return np.array(rows)


@dataclass(frozen=True)
class FeedSafety:
    T_limit: float
    feasible: bool  # 在搜尋範圍內是否存在安全的進料時間
    t_feed_min: float  # 最短安全進料時間 s（不可行時為 nan）
    q_max: float  # 最大安全進料體積流率 m^3/s
    MTSR_max: float  # 在 t_feed_min 下的最大 MTSR
    batch_MTSR: float  # 全部一次加入（批次）時的 MTSR = T_mix + ΔT_ad
    scan: tuple = ()  # (進料秒數, 最大 MTSR, 最高槽溫, 最大累積度)；繪圖沿用同一批試算

    @property
    def t_feed_min_h(self):
        return self.t_feed_min / SECONDS_PER_HOUR

    @property
    def q_max_m3_per_h(self):
        return self.q_max * SECONDS_PER_HOUR


def max_safe_feed_rate(reactor, T_limit, t_lo=60.0, t_hi=48 * SECONDS_PER_HOUR, n_scan=25, rtol=1e-8):
    """找最短進料時間 t_feed（即最大進料速率），使 max_t MTSR(t) ≤ T_limit。

    max MTSR 一般隨 t_feed 遞減，但溫度過低時累積反而增加，不保證單調。因此先在
    對數尺度上粗掃描 n_scan 點，找出第一個符合限制的取樣點，
    再於相鄰的不安全點與安全點之間以 brentq 求 max MTSR = T_limit 的交點。
    若所有取樣點皆超限，回傳 feasible=False。
    """
    positive(T_limit=T_limit, t_lo=t_lo, t_hi=t_hi, rtol=rtol)
    check_samples(n_scan)
    if t_lo >= t_hi:
        raise ValueError("進料搜尋區間必須遞增。")
    s_grid = np.linspace(np.log(t_lo), np.log(t_hi), n_scan)
    times = np.exp(s_grid)
    # 避免 exp(log(60)) 略小於 60，搜尋和回報都保留實際端點。
    times[0], times[-1] = t_lo, t_hi
    if not np.all(np.diff(s_grid) > 0):
        raise ValueError("搜尋點過密，超過浮點數解析度。")
    grid = mtsr_max_vs_feed_time(reactor, times, rtol=rtol)
    batch = reactor.batch_MTSR
    samples = dict(zip(s_grid, times))

    def seconds(s):
        return float(samples[s]) if s in samples else float(np.exp(s))

    def g(s):
        return simulate_semibatch(reactor, seconds(s), rtol=rtol).MTSR_max - T_limit

    scan = tuple(map(tuple, grid))
    g_grid = grid[:, 1] - T_limit
    valid = np.flatnonzero(g_grid <= 0)
    if not valid.size:
        return FeedSafety(T_limit, False, np.nan, np.nan, float(g_grid.min() + T_limit), batch, scan)
    i = valid[0]
    s_star = s_grid[i]
    if i:
        s_star = brentq(g, s_grid[i-1], s_grid[i], xtol=1e-9)
        # 在根的可行側回報，避免求根殘差把解推到上限之外。
        if g(s_star) > 0:
            s_star = min(s_grid[i], s_star + 1e-8)
            if g(s_star) > 0:
                raise RuntimeError("進料交點未通過代回檢查")
    tf = seconds(s_star)
    return FeedSafety(T_limit, True, tf, reactor.V_feed / tf, float(g(s_star) + T_limit), batch, scan)


@dataclass(frozen=True)
class FeedCheck:
    label: str
    hours: float
    flow_m3_h: float
    peak_K: float
    limit_K: float

    @property
    def margin_K(self):
        return self.limit_K - self.peak_K

    @property
    def meets_limit(self):
        return self.margin_K >= 0


def check_feed_settings(reactor, boundary, *, step_h=0.05, max_h=12.0):
    """把兩位小數及向上取到滑桿刻度的候選時間重新代回。不可假設峰值單調。"""
    positive(step_h=step_h, max_h=max_h)
    if step_h > max_h:
        raise ValueError("請指定有效的進料時間刻度和上限")
    if not boundary.feasible:
        return ()
    positive(t_feed_min_h=boundary.t_feed_min_h, T_limit=boundary.T_limit)
    # 依顯示的十進位規則取整，兩個候選值都必須再代回。
    exact = Decimal(str(boundary.t_feed_min_h))
    step = Decimal(str(step_h))
    rounded = float(exact.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    slider = float((exact / step).to_integral_value(rounding=ROUND_CEILING) * step)
    candidates = [("四捨五入", rounded)]
    if slider <= max_h:
        candidates.append(("滑桿向上取整", slider))
    checks, peaks = [], {}
    for label, hours in candidates:
        if hours <= 0:
            continue
        if hours not in peaks:
            peaks[hours] = simulate_semibatch(reactor, hours * SECONDS_PER_HOUR).MTSR_max
        checks.append(FeedCheck(label, hours, reactor.V_feed / hours, peaks[hours], boundary.T_limit))
    return tuple(checks)
