"""T2 Laboratories（2007-12-19）MCMT 反應器爆炸重建。

模型與參數取自 Fogler, Elements of Chemical Reaction Engineering 5e, Example 13-6
（Living Example Problem LEP-13-6；Willey, Fogler & Cutlip, Process Safety Progress 30(1), 2011）。

反應 1（metalation）：A (MCP) + B (Na) → C + ½ D (H2)，  -r1A = k1A·CA·CB
反應 2（diglyme 分解）：S → 3 D + 副產物，             -r2S = k2S·CS

單位沿用原始模型：時間 h、濃度 mol/dm³、體積 dm³、壓力 atm、溫度 K、熱量 J。

相對於原始 LEP 的修改：
1. 以 solve_ivp（Radau，隱式）＋事件偵測取代 odeint ＋ 停止開關 SW1。
2. 破裂片（rupture disk）一旦破裂即保持開啟（原模型在 P 降回設定壓力以下時會「重新關閉」）。
3. 可設定冷卻在某時間恢復（UA 分段），以及破裂片設定壓力，用於 what-if 分析。
"""

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from ._checks import nonnegative, positive, require_finite

R_FOGLER = 8.31  # J/(mol·K)，原模型使用的數值
R_GAS = 0.082  # atm·dm³/(mol·K)
PSI_PER_ATM = 14.696


def psig_to_atm_abs(psig):
    require_finite(psig=psig)
    if psig <= -PSI_PER_ATM:
        raise ValueError("絕對壓力必須為正。")
    return psig / PSI_PER_ATM + 1.0


@dataclass(frozen=True)
class T2Params:
    V0: float = 4000.0  # 液相體積 dm³
    VH: float = 5000.0  # 頂部氣相空間 dm³
    dH1: float = -45400.0  # J/mol Na
    dH2: float = -3.2e5  # J/mol diglyme
    sum_NCp: float = 1.26e7  # J/K
    A1: float = 4e14  # dm³/(mol·h)
    E1: float = 128000.0  # J/mol
    A2: float = 1e84  # 1/h
    E2: float = 800000.0  # J/mol
    Cv1: float = 3360.0  # mol/(atm·h)，1 吋排放管
    Cv2: float = 53600.0  # mol/(atm·h)，4 吋破裂片管線
    FD_control_max: float = 11400.0  # 壓力控制閥可維持定壓的最大氣體流率 mol/h
    P_set: float = 28.2  # 破裂片設定壓力 atm（絕對）＝ 400 psig
    P_rupture: float = 45.0  # 視為反應器破裂的壓力 atm（原模型停止條件）
    T_stop: float = 600.0  # 原模型停止溫度 K
    UA: float = 0.0  # J/(h·K)，冷卻失效 = 0
    Ta: float = 373.15  # 冷卻水溫 K
    CA0: float = 4.3
    CB0: float = 5.1
    CS0: float = 3.0
    P0: float = 4.4  # atm（50 psig 操作壓力）
    T0: float = 422.0  # K
    t_restore: float = np.inf  # 冷卻恢復時間 h
    UA_restore: float = 0.0  # 恢復後的 UA

    def with_(self, **changes):
        return replace(self, **changes)

    def k1(self, T):
        return self.A1 * np.exp(-self.E1 / (R_FOGLER * T))

    def k2(self, T):
        return np.exp(np.log(self.A2) - self.E2 / (R_FOGLER * T))


def _rhs(t, y, p, UA, disk_open):
    CA, CB, CS, P, T = y
    r1A = -p.k1(T) * max(CA, 0.0) * max(CB, 0.0)
    r2S = -p.k2(T) * max(CS, 0.0)
    FD = (-0.5 * r1A - 3.0 * r2S) * p.V0
    if disk_open:
        F_vent = (P - 1.0) * (p.Cv1 + p.Cv2)
    elif FD < p.FD_control_max:
        F_vent = FD
    else:
        F_vent = (P - 1.0) * p.Cv1
    Qg = p.V0 * (r1A * p.dH1 + r2S * p.dH2)
    Qr = UA * (T - p.Ta)
    return [r1A, r1A, r2S, (FD - F_vent) * R_GAS * T / p.VH, (Qg - Qr) / p.sum_NCp]


@dataclass
class T2Result:
    t: np.ndarray
    y: np.ndarray
    t_disk_burst: float
    t_rupture: float
    t_decomp_onset: float
    params: T2Params
    diverged: bool = False
    nfev: int = 0
    steps: int = 0

    @property
    def CA(self):
        return self.y[0]

    @property
    def CS(self):
        return self.y[2]

    @property
    def P(self):
        return self.y[3]

    @property
    def T(self):
        return self.y[4]

    @property
    def exploded(self):
        return np.isfinite(self.t_rupture)

    @property
    def stop_cause(self):
        """停止條件與破裂片事件分開記錄，未觸發時不把觀察期末當成破裂。"""
        if self.diverged:
            raise RuntimeError("積分未收斂，無法判定停止條件")
        if not self.exploded:
            return None
        return "壓力" if self.P[-1] >= self.params.P_rupture - 1e-4 else "溫度"

    def heat_rates(self):
        p = self.params
        r1A = -p.k1(self.T) * np.maximum(self.CA, 0) * np.maximum(self.y[1], 0)
        r2S = -p.k2(self.T) * np.maximum(self.CS, 0)
        Qg = p.V0 * (r1A * p.dH1 + r2S * p.dH2)
        UA = np.where(self.t >= p.t_restore, p.UA_restore, p.UA)
        return Qg, UA * (self.T - p.Ta)


def simulate_t2(p=None, t_end=4.0, T_decomp=470.0, rtol=1e-8, max_step=0.01, *, method="Radau", atol=None,
                disk_first_step=None):
    """模擬 T2 反應器；回傳時間序列與事件時間（破裂片破裂、反應器破裂、分解開始）。"""
    p = p if p is not None else T2Params()
    positive(V0=p.V0, VH=p.VH, sum_NCp=p.sum_NCp, T0=p.T0, Ta=p.Ta, P0=p.P0,
             P_set=p.P_set, P_rupture=p.P_rupture, T_stop=p.T_stop, T_decomp=T_decomp,
             A2=p.A2, t_end=t_end, rtol=rtol)
    nonnegative(UA=p.UA, UA_restore=p.UA_restore, CA0=p.CA0, CB0=p.CB0, CS0=p.CS0,
                A1=p.A1, E1=p.E1, E2=p.E2, Cv1=p.Cv1, Cv2=p.Cv2, FD_control_max=p.FD_control_max)
    require_finite(dH1=p.dH1, dH2=p.dH2)
    if p.t_restore != np.inf:  # 正無窮大表示全程不切換。
        nonnegative(t_restore=p.t_restore)
    if max_step != np.inf:
        positive(max_step=max_step)
    if disk_first_step is not None:
        positive(disk_first_step=disk_first_step)
    y = np.array([p.CA0, p.CB0, p.CS0, p.P0, p.T0], dtype=float)
    t = 0.0
    disk_open = p.P0 >= p.P_set
    diverged = False
    t_disk = 0.0 if disk_open else np.inf
    t_rupt = 0.0 if p.P0 >= p.P_rupture or p.T0 >= p.T_stop else np.inf
    t_decomp = 0.0 if p.T0 >= T_decomp else np.inf
    nfev = 0
    if atol is None:
        atol = [1e-9, 1e-9, 1e-9, 1e-7, 1e-6]
    ts, ys = [np.array([t])], [y[:, None]]

    def ev_disk(tt, yy, *a):
        return yy[3] - p.P_set

    ev_disk.terminal, ev_disk.direction = True, 1

    def ev_rupture(tt, yy, *a):
        return min(p.P_rupture - yy[3], p.T_stop - yy[4])

    ev_rupture.terminal, ev_rupture.direction = True, -1

    def ev_decomp(tt, yy, *a):
        return yy[4] - T_decomp

    ev_decomp.terminal, ev_decomp.direction = False, 1

    while t < t_end and not np.isfinite(t_rupt):
        UA = p.UA_restore if t >= p.t_restore else p.UA
        seg_end = min(t_end, p.t_restore) if t < p.t_restore else t_end
        events = [ev_rupture, ev_decomp] + ([] if disk_open else [ev_disk])
        # 破裂片開啟後時間尺度急縮。比較積分器時可指定一致的起始步長。
        first_step = min(disk_first_step, seg_end-t) if disk_first_step and t == t_disk else None
        sol = solve_ivp(_rhs, (t, seg_end), y, method=method, args=(p, UA, disk_open), events=events,
                        rtol=rtol, atol=atol, max_step=max_step, first_step=first_step)
        nfev += sol.nfev
        ts.append(sol.t[1:])
        ys.append(sol.y[:, 1:])
        if sol.t_events[1].size and not np.isfinite(t_decomp):
            t_decomp = float(sol.t_events[1][0])
        t, y = sol.t[-1], sol.y[:, -1].copy()
        if not np.isfinite(y).all():
            diverged = True
            break
        if sol.status == 1:
            if sol.t_events[0].size:
                t_rupt = float(sol.t_events[0][0])
                break
            if not disk_open and sol.t_events[2].size:
                disk_open = True
                t_disk = float(sol.t_events[2][0])
                continue
        elif sol.status < 0:
            # 末點只是積分器最後能解析的狀態，不能當成事件根。
            diverged = True
            break
    return T2Result(np.concatenate(ts), np.concatenate(ys, axis=1), t_disk, t_rupt, t_decomp, p, diverged,
                    nfev, sum(len(segment) for segment in ts) - 1)


def critical_UA(p=None, UA_hi=2e7, t_end=24.0):
    """二分法找出「不會破裂」所需的最小 UA（冷卻自 t=0 起正常運作）。"""
    p = p if p is not None else T2Params()
    if not np.isfinite(UA_hi) or UA_hi <= 0:
        raise ValueError("UA 上限須為有限正數")

    def exploded(ua):
        result = simulate_t2(p.with_(UA=ua, t_restore=np.inf), t_end=t_end, max_step=0.05)
        if result.diverged:
            raise RuntimeError("積分未收斂，無法判定臨界 UA")
        return result.exploded

    if not exploded(0.0):
        return 0.0
    if exploded(UA_hi):
        raise ValueError("UA_hi 仍會破裂，請提高上限")
    lo, hi = 0.0, UA_hi
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if exploded(mid):
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e3:
            break
    return hi


@dataclass(frozen=True)
class RestoreTrial:
    """一次試算的要求時刻與實際終點。失冷曲線可能在要求恢復之前就已停止。"""
    request_h: float
    end_h: float
    cause: str | None

    @property
    def failed(self):
        return self.cause is not None


@dataclass(frozen=True)
class RestoreWindow:
    """最晚未觸發與最早觸發停止條件的兩次試算。None 表示區間內缺少該端點。"""
    last_clear: float | None
    first_failure: float | None
    observations: tuple[RestoreTrial, ...]

    @property
    def trials(self):
        """保留供反推與舊腳本使用的 (要求恢復時間, 是否觸發停止條件)。"""
        return tuple((obs.request_h, obs.failed) for obs in self.observations)


def restore_window(UA_restore, p=None, t_hi=4.0, t_end=24.0, tol=1e-3):
    """假設延後恢復只會使結果惡化。先驗兩端，保留每次模擬供稽核。"""
    if not (0 < tol < t_hi <= t_end and np.isfinite([UA_restore, t_hi, t_end]).all()):
        raise ValueError("請檢查觀察時間、搜尋範圍及精度")
    p = p or T2Params()
    if UA_restore < p.UA or p.UA < 0:
        raise ValueError("恢復後的冷卻能力不得低於原值")
    trials = []

    def fails(tr):
        res = simulate_t2(p.with_(t_restore=tr, UA_restore=UA_restore), t_end=t_end, max_step=0.05)
        if res.diverged:
            raise RuntimeError("積分未收斂，無法判定恢復界線")
        trials.append(RestoreTrial(tr, float(res.t[-1]), res.stop_cause))
        return res.exploded

    lo, hi = 0.0, t_hi
    if fails(lo):
        return RestoreWindow(None, lo, tuple(trials))
    if not fails(hi):
        return RestoreWindow(hi, None, tuple(trials))
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            raise ValueError("精度超過浮點數解析度")
        if fails(mid):
            hi = mid
        else:
            lo = mid
    return RestoreWindow(lo, hi, tuple(trials))


def latest_restore_time(UA_restore, p=None, t_hi=4.0, t_end=24.0):
    """舊繪圖 API。無可行時刻時回傳 NaN，完整狀態見 restore_window。"""
    t = restore_window(UA_restore, p, t_hi, t_end).last_clear
    return np.nan if t is None else t


def semenov_UA_estimate(p, T_plateau):
    """Semenov 觀點的臨界 UA：metalation 結束後溫度停在 T_plateau，
    若分解放熱 Q_g2(T) 大於移熱 UA·(T - Ta)，溫度會越過 Semenov 不穩定穩態而失控；
    故 UA_crit ≈ Q_g2(T_plateau) / (T_plateau - Ta)，其中 Q_g2 = (-ΔH2)·k2·CS0·V0。"""
    qg2 = -p.dH2 * p.k2(T_plateau) * p.CS0 * p.V0
    return qg2 / (T_plateau - p.Ta)


def decomposition_self_heat_rate(p, T):
    """僅考慮 diglyme 分解時的絕熱自熱速率 dT/dt [K/h]。"""
    return -p.dH2 * p.k2(T) * p.CS0 * p.V0 / p.sum_NCp


def metalation_dT_ad(p):
    """反應 1 完全反應的絕熱溫升；A (4.3 mol/dm³) 為限量反應物。"""
    return -p.dH1 * min(p.CA0, p.CB0) * p.V0 / p.sum_NCp


def decomposition_td24(p, T_lo=400.0, T_hi=600.0):
    """以 TMR_ad = R·T²/(E·dT/dt) = 24 h 求 diglyme 分解的 TD24（使用模型的 R = 8.31）。"""
    f = lambda T: np.log(R_FOGLER * T**2 / (p.E2 * decomposition_self_heat_rate(p, T))) - np.log(24.0)
    return brentq(f, T_lo, T_hi, xtol=1e-8)
